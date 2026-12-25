"""Does the alias model (Connes-Kastoris trial vector, WKB tail, summed over the TRUE zeta zeros; tw5_alias_model.py)
contain the wave of a whole number q at cut-offs BELOW q?   (Task 3: the gap for q above the cut-off.)

(A) small cut-offs c = 1.25 .. 4, step 1/32 (the stored scan results/exp33/small_cutoffs.json, matrix 180 -> infinite):
    the same window fits as results/exp33/enter_test.txt, for the measured ln rho and for the model ln A.
(B) model only, fine grid (step 1/64, so nothing folds): wave of q = 5, 7, 9, 11 fitted in windows below and above c = q.
    Size is given in units of  (1/sqrt q) * amp_sp(x*_q, c)  (so the number is the model's own "kappa").
Nothing is fitted to the measurement.  Output: results/exp33_theory/tw7_above_cutoff.txt
"""
import json, math
from pathlib import Path
import numpy as np
import tw_core as tw
from tw5_alias_model import alias_sum, joint

ROOT = Path(__file__).resolve().parents[2]
OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)

def detr(c, v, order):
    u = (c - c.mean()) / (c.max() - c.min())
    return v - np.polyval(np.polyfit(u, v, order), u)

def fitwin(c, y, freqs, order):
    """joint fit: polynomial trend + fixed frequencies; returns {f: (amp, phase)} with y ~ amp cos(2 pi (f c + phase))."""
    u = (c - c.mean()) / (c.max() - c.min())
    cols = [u ** j for j in range(order + 1)]
    for f_ in freqs:
        cols += [np.cos(tw.TWO_PI * f_ * c), np.sin(tw.TWO_PI * f_ * c)]
    A = np.vstack(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = {}
    for i, f_ in enumerate(freqs):
        a, b = co[order + 1 + 2 * i], co[order + 2 + 2 * i]
        res[f_] = (math.hypot(a, b), (math.atan2(-b, a) / tw.TWO_PI) % 1.0)
    return res

def unit(q, c):
    xs = (q + 1 / q) / 2
    return (1 / math.sqrt(q)) * (math.sqrt(2) / math.pi) / (np.sqrt(c) * xs * (xs * xs - 1) ** 0.25)

def phase_formula(q, c, r0=True):
    xs = (q + 1 / q) / 2
    r0v = math.atan(math.pi / (2 * math.log(2 * c * xs))) / tw.TWO_PI if r0 else 0.0
    return (-7 / 8 + (9 / 8) * (2 / math.pi) * math.asin(1 / xs) - r0v - 0.125) % 1.0

# ---------- (A) small cut-offs
sm = json.load(open(ROOT / "results" / "exp33" / "small_cutoffs.json"))
rows = sm["rows"] if isinstance(sm, dict) and "rows" in sm else sm
try:
    cs = np.array([r["c"] for r in rows]); rho = np.array([r["rho"] for r in rows])
except Exception:
    keys = sorted(rows, key=float); cs = np.array([float(k) for k in keys]); rho = np.array([rows[k]["rho"] if "rho" in rows[k] else rows[k]["rho_inf"] for k in keys])
A0 = np.array([alias_sum(c) for c in cs])
A1 = np.array([alias_sum(c, r0=1) for c in cs])
pr("(A) small cut-offs, %d points from %g to %g.  Measured: ln rho (infinite matrix).  Model: ln A, alias sum over the true zeros." % (len(cs), cs[0], cs[-1]))
for nm, a, b in (("c = 2 to 4", 2.0, 4.01), ("c = 1.25 to 2", 1.2, 2.0), ("c = 1.25 to 4", 1.2, 4.01)):
    m = (cs >= a) & (cs < b)
    ym = detr(cs[m], np.log(rho[m]), 3)
    pr("    %-14s (%d points, cubic trend removed): rms measured %.4f, model %.4f, model with r0 %.4f;  correlation measured/model %+.3f, with r0 %+.3f"
       % (nm, m.sum(), ym.std(), detr(cs[m], np.log(A0[m]), 3).std(), detr(cs[m], np.log(A1[m]), 3).std(),
          np.corrcoef(ym, detr(cs[m], np.log(A0[m]), 3))[0, 1], np.corrcoef(ym, detr(cs[m], np.log(A1[m]), 3))[0, 1]))
pr("    window fits as in results/exp33/enter_test.txt (quadratic trend; amplitude in units of (1/sqrt q) amp_sp at mid-window, i.e. 'ratio to the law without factor'):")
pr("      q   window          where     measured: size  phase |  model: size  phase |  model + r0: size  phase |  formula phase (with r0)")
for q, a, b, fr in ((2, 1.25, 1.97, [1.5]), (2, 2.03, 2.97, [1.5]), (2, 3.03, 4.0, [1.5]), (3, 1.25, 1.97, [1.5, 8 / 3]), (3, 2.03, 2.97, [1.5, 8 / 3]), (3, 3.03, 4.0, [1.5, 8 / 3])):
    m = (cs >= a - 1e-9) & (cs <= b + 1e-9)
    f_ = q - 1 / q
    cm = cs[m].mean()
    u_ = unit(q, cm)
    r = [fitwin(cs[m], np.log(v[m]), fr, 2)[f_] for v in (rho, A0, A1)]
    pr("      %d   %.2f to %.2f   %-6s      %.2f   %.3f |      %.2f   %.3f |      %.2f   %.3f |   %.3f"
       % (q, a, b, "BELOW" if b < q else "above", r[0][0] / u_, r[0][1], r[1][0] / u_, r[1][1], r[2][0] / u_, r[2][1], phase_formula(q, cm)))

# ---------- (B) fine grid, model only
pr("")
pr("(B) model only, step 1/64: wave of q fitted (cubic trend + waves of 2, 3, 4, 5, 6, 7 and q together) in windows below and above c = q")
cf = np.arange(4.0, 12.0 + 1e-9, 1 / 64)
Af = np.array([alias_sum(c) for c in cf])
base = [1.5, 8 / 3, 3.75, 4.8, 35 / 6, 48 / 7]
pr("      q   window            where    model size (units (1/sqrt q) amp_sp)   phase   formula phase (r0 = 0)   kappa_q = ln(c(1+q^-2))/M(c)")
import tw4_norm_k as t4
for q, wins in ((5, ((4.0, 4.95), (5.05, 7.0), (7.0, 12.0))), (7, ((4.0, 6.95), (7.05, 10.0), (10.0, 12.0))), (9, ((4.0, 8.95), (9.05, 12.0))), (11, ((4.0, 7.5), (7.5, 10.95))), (13, ((4.0, 8.0), (8.0, 12.0)))):
    f_ = q - 1 / q
    for a, b in wins:
        m = (cf >= a - 1e-9) & (cf <= b + 1e-9)
        fr = sorted(set(base + [f_]))
        cm = cf[m].mean()
        r = fitwin(cf[m], np.log(Af[m]), fr, 3)[f_]
        pr("      %-2d  %5.2f to %5.2f   %-6s        %.3f                         %.3f      %.3f                  %.3f"
           % (q, a, b, "BELOW" if b < q else "above", r[0] / unit(q, cm), r[1], phase_formula(q, cm, r0=False), math.log(cm * (1 + q ** -2.0)) / t4.M_of(cm)))
(OUT / "tw7_above_cutoff.txt").write_text("\n".join(out) + "\n")
