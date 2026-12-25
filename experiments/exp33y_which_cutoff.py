"""Experiment 33, part 25: which cut-off decides whether a whole number makes a wave?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33y_which_cutoff.py stored

For zeta a number n makes no wave while the cut-off c is below n (F33.23 c, seen for n = 2).  For a character the law
is written in d = c / conductor, but the form itself contains the prime powers up to the TRUE cut-off c.  So there are
two candidate rules for a character:   rule C: the wave of n exists when n < c;      rule D: when n < d.
"stored": exploration on scans that were already read (NOT blind).  The registered formula 1 (F33.21) is evaluated in
three variants: every term everywhere ("all"); each term only where its numbers are below d ("n < d"); each term only
where its numbers are below c ("n < c"; for zeta the same as "n < d").  Correlation with the measured wave (cubic trend
removed from both) on the whole scan and on the low part of the scan, where the variants differ most.
Output: results/exp33/which_cutoff_stored.txt
"""
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def variant(fam, d, rule):
    """Formula 1 with a 0/1 mask on every term.  rule: 'all', 'd' (numbers below d), 'c' (numbers below c)."""
    d = np.asarray(d, dtype=float)
    cond = ph.FAM[fam][0]
    lim = {"all": np.full(len(d), 1e9), "d": d, "c": d * cond}[rule]
    W = np.zeros(len(d))
    qs = [q for q in wf.PP if q <= wf.QMAX and ph.chi(fam, q)]
    for q in qs:
        W += (q < lim) * ph.chi(fam, q) * wf.a_of(q) * wf.term(fam, q, d)
    for q1 in qs:
        for q2 in qs:
            if q1 > q2 and q1 / q2 - q2 / q1 >= 0.4:
                W -= (q1 < lim) * ph.chi(fam, q1) * ph.chi(fam, q2) * wf.a_of(q1) * wf.a_of(q2) * wf.term(fam, q1 / q2, d)
    return wf.K * W


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1]) if np.std(a) > 0 and np.std(b) > 0 else float("nan")


def stored():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("Which cut-off decides?  Formula 1 in three variants against the stored scans (exploration, not blind).")
    pr("correlation of the formula with the measured wave; cubic trend removed from both on the stated window")
    pr()
    pr("%-7s %-14s %8s %8s %8s" % ("family", "window", "all", "n < d", "n < c"))
    for fam, lo, hi, inf in (("zeta", 4, 10, True), ("chi3", 4, 9, False), ("chi4", 4, 9, False), ("chi5", 4, 9, False),
                             ("chi7", 4, 9, False), ("chi8m", 4, 9, False), ("chi12", 4, 9, False)):
        d, v = wf.measured(fam, lo, hi, inf) if fam == "zeta" else wf.measured(fam)
        for a, b in ((lo, hi), (lo, lo + 1.5), (lo, lo + 3), (lo + 3, hi)):
            m = (d >= a - 1e-9) & (d <= b + 1e-9)
            y = wf.detr(d[m], v[m])
            row = [corr(y, wf.detr(d[m], variant(fam, d[m], r))) for r in ("all", "d", "c")]
            pr("%-7s %-14s %8.3f %8.3f %8.3f" % (fam, "%g to %g" % (a, b), *row))
        pr()
    (OUT / "which_cutoff_stored.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "stored":
        stored()


# ---- "windows": the wave of one number, fitted below and above d = number (stored scans, exploration)
def joint_fit(d, y, freqs):
    cols = []
    for f in freqs:
        cols += [np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d)]
    A = np.array(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return [((math.atan2(-co[2 * i + 1], co[2 * i]) / (2 * math.pi)) % 1.0, math.hypot(co[2 * i], co[2 * i + 1])) for i in range(len(freqs))]


def model_wave(fam, n, d):
    """Phase and size of the single wave of the whole number n by the law, weight chi(n)/sqrt(n), at the mean of d."""
    t = ph.chi(fam, n) / math.sqrt(n) * wf.term(fam, n, d)
    (p, a), = joint_fit(d, t, [n - 1 / n])
    return p, a


def windows(spec=None):
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("The wave of one whole number n, fitted on windows of d below and above d = n (stored scans; exploration).")
    pr("Joint fit with the other strong waves of the family; cubic trend removed on the window first.")
    pr("size = measured size / size by the law with the weight chi(n)/sqrt(n) (no factor K);  the common factor seen so far is about 0.7")
    pr()
    cases = [("chi3", 7, [1.5, 3.75, 4.8, 2.1], [(4, 7), (7, 9)]),
             ("chi12", 7, [4.8, 7 / 5 - 5 / 7], [(4, 7), (7, 9)]),
             ("chi3", 5, [1.5, 3.75, 2.1, 48 / 7], [(4, 5.5), (5.5, 9)]),
             ("chi12", 5, [7 / 5 - 5 / 7, 48 / 7], [(4, 5.5), (5.5, 9)]),
             ("chi4", 5, [8 / 3, 5 / 3 - 3 / 5, 48 / 7], [(4, 5.5), (5.5, 9)]),
             ("chi8m", 5, [8 / 3, 5 / 3 - 3 / 5, 48 / 7], [(4, 5.5), (5.5, 9)]),
             ("chi5", 7, [1.5, 8 / 3, 3.75, 5 / 6], [(4, 7), (7, 9)]),
             ("chi7", 5, [1.5, 8 / 3, 3.75, 5 / 6], [(4, 5.5), (5.5, 9)])]
    for fam, n, others, wins in cases:
        d, v = wf.measured(fam)
        for a, b in wins:
            m = (d >= a - 1e-9) & (d <= b + 1e-9)
            y = wf.detr(d[m], v[m])
            got = joint_fit(d[m], y, [n - 1 / n] + others)[0]
            pm, am = model_wave(fam, n, d[m])
            off = (got[0] - pm + 0.5) % 1.0 - 0.5
            c0, c1 = a * ph.FAM[fam][0], b * ph.FAM[fam][0]
            pr("%-6s n = %d, d = %g to %g (%2d points; true cut-off %g to %g): size %.2f, phase %+.3f from the law   [%s]"
               % (fam, n, a, b, int(m.sum()), c0, c1, got[1] / am, off, "n above d on most of the window" if b <= n + 0.5 else "n below d on most of the window"))
        pr()
    (OUT / "which_cutoff_windows.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "windows":
    windows()


# ---- "enter5": how the wave of a prime switches on when the cut-off of zeta passes it (stored data, exploration)
def zeta_all():
    """ln rho for an infinite matrix: c = 1.25 to 4 (step 1/32, small_cutoffs.txt) and 4 to 12 (step 1/16, limits.json)."""
    import json
    rows = {}
    for line in open(OUT / "small_cutoffs.txt"):
        t = line.split()
        if len(t) == 7 and t[0][0].isdigit():
            rows[float(t[0])] = math.log(float(t[6]))
    lim = json.load(open(OUT / "limits.json"))
    for k, v in lim.items():
        if abs(float(k) * 16 - round(float(k) * 16)) < 1e-9 and float(k) <= 12.0001:
            rows[float(k)] = math.log(v["rho_inf"])
    cs = np.array(sorted(rows))
    return cs, np.array([rows[c] for c in cs])


def enter(n=5, width=2.0):
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    c, v = zeta_all()
    known = [1.5, 8 / 3, 3.75, 4.8, 35 / 6, 5 / 6]
    f = n - 1 / n
    others = [x for x in known if abs(x - f) > 1e-6]
    pr("zeta: the wave of %d (%.3f swings per unit) on sliding windows of width %g (stored values for an infinite matrix; exploration)" % (n, f, width))
    pr("joint fit with the waves at %s; cubic trend removed on each window" % ", ".join("%.3f" % x for x in others))
    pr("size = measured / law (weight 1/sqrt(n), no common factor)")
    lo = max(2.0, n - 3.0)
    while lo + width <= min(12.0, n + 5.0) + 1e-9:
        m = (c >= lo - 1e-9) & (c <= lo + width + 1e-9)
        if lo < 4 < lo + width:            # two step sizes in one window: keep the coarse grid only
            m &= np.abs(c * 16 - np.round(c * 16)) < 1e-9
        y = wf.detr(c[m], v[m])
        got = joint_fit(c[m], y, [f] + others)[0]
        pm, am = model_wave("zeta", n, c[m])
        off = (got[0] - pm + 0.5) % 1.0 - 0.5
        pr("   c = %4.1f to %4.1f (%2d points): size %.2f, phase %+.3f from the law   %s" % (lo, lo + width, int(m.sum()), got[1] / am, off, "(all below %d)" % n if lo + width <= n else ("(all above %d)" % n if lo >= n else "")))
        lo += 0.5
    (OUT / ("which_cutoff_enter%d.txt" % n)).write_text("\n".join(out) + "\n")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "enter":
    enter(int(sys.argv[2]) if len(sys.argv) > 2 else 5, float(sys.argv[3]) if len(sys.argv) > 3 else 2.0)


# ---- "zeta_above": the waves of the whole numbers 2..10 on the small cut-offs of zeta, where most of them are ABOVE the cut-off
def zeta_above():
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    c, v = zeta_all()
    ns = [2, 3, 4, 5, 6, 7, 8, 9, 10]
    fr = [n - 1 / n for n in ns] + [3 / 2 - 2 / 3]
    pr("zeta at small cut-offs (stored values for an infinite matrix, step 1/32; exploration, the data were read before).")
    pr("Joint fit of the waves of 2..10 and of the pair 3/2; cubic trend removed.  size = measured / law (weight 1/sqrt(n), no common factor)")
    for lo, hi in ((1.5, 3), (2, 3.5), (2, 4), (2.5, 4), (1.25, 2.5)):
        m = (c >= lo - 1e-9) & (c <= hi + 1e-9)
        yy = wf.detr(c[m], v[m])
        got = joint_fit(c[m], yy, fr)
        pr()
        pr("c = %g to %g (%d points)" % (lo, hi, int(m.sum())))
        for i, n in enumerate(ns):
            pm, am = model_wave("zeta", n, c[m])
            off = (got[i][0] - pm + 0.5) % 1 - 0.5
            pr("    n = %2d (%.3f): size %.2f, phase %+.3f from the law   %s" % (n, fr[i], got[i][1] / am, off, "[n ABOVE the cut-off on the whole window]" if n >= hi else ""))
    (OUT / "which_cutoff_zeta_above.txt").write_text("\n".join(out) + "\n")


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "zeta_above":
    zeta_above()
