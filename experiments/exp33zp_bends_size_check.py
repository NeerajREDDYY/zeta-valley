"""Experiment 33, part 40: do the bends below whole-number cut-offs depend on the matrix size?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zp_bends_size_check.py run
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zp_bends_size_check.py compare

The fine runs of F33.48 (zeta near 5, 6, 7; matrix size 240) and F33.53 (chi mod 4 near 13, 15; size 200) again with
other matrix sizes: zeta 7 and 6 at 320, zeta 5 at 160, chi mod 4 near 13 and 15 at 280.  Same programs, same grid.
Data: results/exp33/bends_size_check.json and char_bends_size_check.json (separate files, so that the scripts that read
bends.json and char_bends.json see one size only).  Output: results/exp33/bends_size_check.txt
"""
import json
import sys

import numpy as np

import exp33zd_bends as zb
import exp33zh_char_bends as cb

OUT = zb.OUT
ZP = OUT / "bends_size_check.json"
CP = OUT / "char_bends_size_check.json"


def curv(rows):
    v = np.array([r[1] for r in sorted(rows)])
    return (v[2:] - 2 * v[1:-1] + v[:-2]) * 64 ** 2


if __name__ == "__main__":
    if sys.argv[1] == "run":
        zb.PATH = ZP
        cb.PATH = CP
        zb.run([5], 160)
        cb.run("chi4", [13, 15], 280)
        zb.run([7, 6], 320)
    else:
        out = []

        def pr(s=""):
            out.append(s)
            print(s)

        pr("Curvature of ln eps (second difference, step 1/64, times 64^2) with two matrix sizes; rows from m - 12/64 to m + 6/64")
        a = json.load(open(OUT / "bends.json")); b = json.load(open(ZP)) if ZP.exists() else {}
        for m in (5, 6, 7):
            r1 = [(v["j"], v["ln_eps"]) for v in a.values() if v["m"] == m]
            r2 = [(v["j"], v["ln_eps"]) for v in b.values() if v["m"] == m]
            if len(r2) < 29:
                pr("   zeta m = %d: second size not complete (%d of 29)" % (m, len(r2)))
                continue
            c1 = curv(r1); c2 = curv(r2)
            N1 = [v["N"] for v in a.values() if v["m"] == m][0]; N2 = [v["N"] for v in b.values() if v["m"] == m][0]
            pr("   zeta m = %d: sizes %d and %d: largest difference of the curvature %.3f (largest curvature %.1f)" % (m, N1, N2, np.abs(c1 - c2).max(), np.abs(c1).max()))
            pr("        size %d:  %s" % (N1, "  ".join("%+.1f" % x for x in c1[5:24])))
            pr("        size %d:  %s" % (N2, "  ".join("%+.1f" % x for x in c2[5:24])))
        a = json.load(open(OUT / "char_bends.json")); b = json.load(open(CP)) if CP.exists() else {}
        for m in (13, 15):
            r1 = [(v["j"], v["ln_eps"]) for v in a.values() if v["m"] == m and v["name"] == "chi4"]
            r2 = [(v["j"], v["ln_eps"]) for v in b.values() if v["m"] == m]
            if len(r2) < 29:
                pr("   chi mod 4 m = %d: second size not complete (%d of 29)" % (m, len(r2)))
                continue
            c1 = curv(r1); c2 = curv(r2)
            pr("   chi mod 4 m = %d: sizes 200 and 280: largest difference of the curvature %.3f (largest curvature %.1f)" % (m, np.abs(c1 - c2).max(), np.abs(c1).max()))
            pr("        size 200:  %s" % "  ".join("%+.1f" % x for x in c1[5:24]))
            pr("        size 280:  %s" % "  ".join("%+.1f" % x for x in c2[5:24]))
        (OUT / "bends_size_check.txt").write_text("\n".join(out) + "\n")
