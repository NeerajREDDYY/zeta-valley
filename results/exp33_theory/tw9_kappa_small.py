"""The size factor kappa_n(c) = ln(c (1 + n^-2)) / M(c) at SMALL cut-offs, against the coordinator's new measurements
(FINDINGS F33.33 - F33.36; results/exp33/which_cutoff_zeta_above.txt; char_small/chi4).  c = TRUE cut-off (conductor x d).
The measured sizes were known to me when this was computed (NOT a blind prediction); nothing is fitted.
Output: results/exp33_theory/tw9_kappa_small.txt
"""
import math, io, contextlib
from pathlib import Path
with contextlib.redirect_stdout(io.StringIO()):
    import tw4_norm_k as t4
OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)
def kap(fam, d, n):
    cond, chi = t4.CH[fam]
    c = cond * d
    return math.log(c * (1 + n ** -2.0)) / t4.M_of(c, chi)
pr("kappa_n = ln(c (1 + n^-2)) / M(c), c = conductor x d, evaluated at the two ends and the middle of each window; measured = wave / (law with weight chi(n)/sqrt(n), no factor)")
pr("")
pr("  family   window of d     n    kappa: start  middle  end   | measured size   source")
rows = [("zeta", 1.5, 3.0, 2, "0.48", "which_cutoff_zeta_above.txt"), ("zeta", 1.5, 3.0, 3, "0.41", "same (3 above the cut-off)"),
        ("zeta", 1.5, 3.0, 4, "0.33", "same"), ("zeta", 1.5, 3.0, 5, "0.40", "same"), ("zeta", 1.5, 3.0, 6, "0.30", "same"), ("zeta", 1.5, 3.0, 7, "0.41", "same"),
        ("zeta", 2.0, 4.0, 2, "0.57", "same file, c = 2 to 4"), ("zeta", 2.0, 4.0, 3, "0.43", "same"), ("zeta", 2.0, 4.0, 4, "0.35", "same"),
        ("zeta", 2.0, 5.0, 5, "0.25", "coordinator's message (c = 2 to 5)"), ("zeta", 5.0, 8.0, 5, "0.25", "coordinator's message (c = 5 to 8)"),
        ("zeta", 4.0, 10.0, 2, "0.65", "F33.19"), ("zeta", 4.0, 10.0, 3, "0.47", "phase_checks.txt"), ("zeta", 4.0, 10.0, 4, "0.445", "phase_checks.txt (0.89 in units a_4 = 1/4)"),
        ("zeta", 4.0, 10.0, 5, "0.43", "phase_checks.txt"),
        ("chi4", 1.5, 3.0, 3, "0.66", "F33.35 blind test (3 > d)"), ("chi4", 1.5, 4.0, 5, "0.54", "F33.35 blind test"),
        ("chi4", 1.0, 2.25, 9, "0.40-0.48", "F33.36 (9, 11, 13 above c = 4d)"), ("chi4", 1.0, 2.25, 11, "0.40-0.48", "same"), ("chi4", 1.0, 2.25, 13, "0.40-0.48", "same"),
        ("chi4", 4.0, 9.0, 3, "0.70", "F33.19"), ("chi3", 4.0, 9.0, 2, "0.68", "F33.19"), ("chi7", 4.0, 9.0, 2, "0.59", "F33.2x"),
        ("chi12", 4.0, 9.0, 5, "0.71", "F33.2x"), ("chi5", 4.0, 9.0, 2, "0.74", "F33.2x"), ("chi8m", 4.0, 9.0, 3, "0.71", "F33.2x")]
for fam, d1, d2, n, meas, src in rows:
    pr("  %-6s  %4.2f to %5.2f   %2d       %.3f    %.3f   %.3f  |   %-9s     %s" % (fam, d1, d2, n, kap(fam, d1, n), kap(fam, 0.5 * (d1 + d2), n), kap(fam, d2, n), meas, src))
pr("")
pr("M(c) for zeta at small c: " + ",  ".join("c=%g: %.3f" % (c, t4.M_of(c)) for c in (1.25, 1.5, 2, 2.5, 3, 4, 7, 10)))
(OUT / "tw9_kappa_small.txt").write_text("\n".join(out) + "\n")
