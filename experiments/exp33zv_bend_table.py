"""Experiment 33, part 46: every measured bend below a whole-number cut-off, side by side.  EXPLORATION.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zv_bend_table.py zeta chi4 chi3 chi5

To be run for a system only AFTER its registered outcomes have been read.
For each system and whole number k of the true cut-off: the measured bend B (mean curvature at j = -4..-1 minus mean at
j = -17..-12, steps of 1/64) against the bend of the SINGLE waves alone (numbers 2 to 600, weight chi(n)/sqrt(n)):
q = B measured / B single waves; also the rms ratio and correlation on the part below k (straight line removed).
Then the question of F33.63: is q a product over the primes dividing k?
Output: results/exp33/bend_table.txt
"""
import json
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zi_bend_weights import factor
from exp33zu_char_bends_pairs import B, Pm, d2, grid_c

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"


def rows_of(name):
    """dict k -> (matrix size, list of 29 values of ln eps)"""
    if name == "zeta":
        res = {}
        for f in ("bends.json", "bends2.json"):
            if (OUT / f).exists():
                res.update({f + k: v for k, v in json.load(open(OUT / f)).items()})
        vals = list(res.values())
    else:
        vals = [v for v in json.load(open(OUT / "char_bends.json")).values() if v["name"] == name] if name in ("chi3", "chi4") else []
        for path in sorted(OUT.glob("char_bends_%s_*.json" % name)):         # one file per process (tags)
            vals += list(json.load(open(path)).values())
    out = {}
    for k in sorted({v["m"] for v in vals}):
        r = sorted((v["j"], v["ln_eps"]) for v in vals if v["m"] == k)
        if len(r) == 29:
            out[k] = ([v["N"] for v in vals if v["m"] == k][0], np.array([x[1] for x in r]))
    return out


def kind(k):
    f = factor(k)
    if len(f) == 1:
        return "prime" if list(f.values())[0] == 1 else "prime power"
    return "composite"


def main(names):
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("Every measured bend below a whole number k of the true cut-off, against the bend of the single waves alone. EXPLORATION.")
    pr("q = B measured / B single waves;  in brackets: rms measured / rms single waves, and the correlation, on the part below k (line removed)")
    table = []
    for name in names:
        cond = ph.FAM[name][0]
        pr("   %s:" % name)
        pr("       k   d = k/conductor   sign   kind           matrix size    B measured   B single     q       (rms ratio, correlation)")
        for k, (N, v) in rows_of(name).items():
            c = grid_c(k); cc = c[1:-1]; lo = cc < k - 1e-9
            m2 = d2(v); w2 = d2(Pm(name, 1, c))
            x = m2[lo] - np.polyval(np.polyfit(cc[lo], m2[lo], 1), cc[lo]); y = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
            ch = ph.chi(name, k)
            q = B(m2) / B(w2) if ch else float("nan")
            pr("      %2d      %5.2f          %+d    %-12s      %4d        %+7.1f      %+7.1f    %+5.2f     (%.2f, %+.2f)" % (
                k, k / cond, ch, kind(k), N, B(m2), B(w2), q, x.std() / y.std() if ch else float("nan"), float(np.corrcoef(x, y)[0, 1])))
            if ch:
                table.append((name, k, k / cond, kind(k), q, x.std() / y.std(), float(np.corrcoef(x, y)[0, 1])))
    pr()
    pr("Summary by kind (only cut-offs with d above 2 and a non-zero sign).  Here q is the rms ratio with the sign of the correlation,")
    pr("because in zeta the law's curvature swings up and down inside the window and B is then a poor measure (B of the law is +2.2 below 5 and -80.6 below 7):")
    for kd in ("prime", "prime power", "composite"):
        qs = [(n, k, r * np.sign(cr)) for n, k, d, kk, q, r, cr in table if kk == kd and d > 2]
        if qs:
            pr("   %-12s  q from %+.2f to %+.2f, mean %+.2f   (%s)" % (kd, min(x[2] for x in qs), max(x[2] for x in qs), np.mean([x[2] for x in qs]),
                                                                      ", ".join("%s %d: %+.2f" % x for x in qs)))
    (OUT / "bend_table.txt").write_text("\n".join(out) + "\n")
    (OUT / "bend_table.json").write_text(json.dumps([{"system": a, "k": k, "d": d, "kind": kk, "power": int(list(factor(k).values())[0]) if kk != "composite" else 0,
                                                      "q_B": q, "rms_ratio": r, "correlation": cr} for a, k, d, kk, q, r, cr in table], indent=1))


if __name__ == "__main__":
    main(sys.argv[1:] or ["zeta", "chi4"])
