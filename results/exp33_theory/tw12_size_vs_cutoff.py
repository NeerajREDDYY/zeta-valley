"""Size of the wave of 2 against the cut-off: zero model with the true zeros (cell weights, as exp33c) against kappa_2(c) of the alias picture.
Coefficient = fitted amplitude / ((1/sqrt 2) amp_sp)  = "size relative to the law of F33.19 without a factor".
Joint fit in each window: cubic trend + waves of 2, 3, 4, 5, 3/2, 5/2, 5/3 (amplitudes ~ 1/sqrt c).  Step 1/32.
Output: results/exp33_theory/tw12_size_vs_cutoff.txt
"""
import math, io, contextlib
from pathlib import Path
import numpy as np
import tw_core as tw
from zv.zeros import load_zeros_float
with contextlib.redirect_stdout(io.StringIO()):
    import tw4_norm_k as t4
OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)
G = load_zeros_float(100000)
fr = [1.5, 8 / 3, 3.75, 4.8, 5 / 6, 2.1, 16 / 15]
pr("  window of c     zero model, true zeros (cell weights): size of the wave of 2, phase off | 1/ln(2 c x*) ('resummed' law, section 2)    | kappa_2 (alias picture) | measured (size_and_small.txt / F33.19)")
meas = {(4.0, 6.67): "0.68", (6.67, 9.33): "0.62", (9.33, 12.0): "0.79"}
for c1, c2 in ((4.0, 6.67), (6.67, 9.33), (9.33, 12.0), (12.0, 14.0), (12.0, 20.0), (20.0, 30.0), (40.0, 60.0), (100.0, 120.0), (200.0, 220.0)):
    cs = np.arange(c1, c2 + 1e-9, 1 / 32)
    xmax = 40.0 if c2 <= 60 else 25.0
    P = np.array([tw.model_sum(G, c, xmax=xmax, weights="cell")[0] for c in cs])
    res = tw.fit_waves(cs, P, fr, order=3)[0]
    amp, ph = res[1.5]
    cm = 0.5 * (c1 + c2)
    size = amp / (tw.amp_sp(1.25, 1.0) / math.sqrt(2))
    dph = tw.cyc(ph - tw.phase_const(1.25, cm) % 1.0)
    pr("  %6.2f to %6.2f        %.2f                                              %+.3f     |        %.2f                                  |        %.3f            |   %s"
       % (c1, c2, size, dph, 1 / math.log(2 * cm * 1.25), math.log(cm * 1.25) / t4.M_of(cm), meas.get((c1, c2), "--")))
(OUT / "tw12_size_vs_cutoff.txt").write_text("\n".join(out) + "\n")
