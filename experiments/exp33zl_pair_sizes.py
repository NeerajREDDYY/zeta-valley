"""Experiment 33, part 37: measured sizes of the pair waves of zeta, as a multiple of term(r)/sqrt(n m).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zl_pair_sizes.py

EXPLORATION on data read before (zeta, ln eps at one matrix size, c = 4 to 14, cubic trend removed).
Joint fit of the single waves 2..7 and the pair waves below; size = fitted amplitude / amplitude of term(r, c)/sqrt(n m)
at the middle of the window; sign = +1 if the fitted phase is the law's, -1 if it is half a cycle off.
The Moebius weight asks for sign x size = mu(m) (times the common factor about 0.7); Hardy's weight for mu(m) m/phi(m).
Output: results/exp33/pair_sizes.txt
"""
import math
from pathlib import Path

import numpy as np

import exp33p_wave_formula as wf
from exp33y_which_cutoff import joint_fit

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
SINGLES = [2, 3, 4, 5, 6, 7]
PAIRS = [(3, 2), (5, 2), (7, 2), (4, 3), (5, 3), (7, 3), (5, 4), (7, 4), (7, 5), (7, 6), (6, 5), (8, 3), (9, 2)]


def law(r, c):
    """amplitude and phase (cycles) of term(r, c) at the middle of the window, by a fit of the law itself"""
    f = r - 1 / r
    return joint_fit(c, wf.term("zeta", r, c), [f])[0]


def main():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("zeta, ln eps at one matrix size, cubic trend removed; joint fit of the single waves of 2..7 and 13 pair waves. EXPLORATION, data read before.")
    pr("size = fitted amplitude / [amplitude of the law's term / sqrt(n m)];  off = fitted phase minus the law's phase for a wave with a MINUS sign (cycles)")
    for lo, hi in ((4, 14), (4, 9), (9, 14)):
        c, y = wf.measured("zeta", lo, hi)
        y = wf.detr(c, y)
        freqs = [n - 1 / n for n in SINGLES] + [n / m - m / n for n, m in PAIRS]
        fit = joint_fit(c, y, freqs)
        pr("   c = %d to %d (%d points):" % (lo, hi, len(c)))
        line = "      singles:"
        for i, n in enumerate(SINGLES):
            p, a = law(n, c)
            off = (fit[i][0] - p + 0.5) % 1 - 0.5
            line += "  %d: %.2f (%+.2f)" % (n, fit[i][1] / (a / math.sqrt(n)), off)
        pr(line + "      [off for a PLUS sign]")
        line = "      pairs:  "
        for j, (n, m) in enumerate(PAIRS):
            p, a = law(n / m, c)
            off = (fit[len(SINGLES) + j][0] - (p + 0.5) + 0.5) % 1 - 0.5
            line += "  %d/%d: %.2f (%+.2f)" % (n, m, fit[len(SINGLES) + j][1] / (a / math.sqrt(n * m)), off)
        pr(line)
    (OUT / "pair_sizes.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
