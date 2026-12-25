"""Task 4: pair waves with ratio r close to 1 (stationary height x* = (r + 1/r)/2 close to the end x = 1).

Inside the zero model the wave of a ratio r is  K_r(d) = integral_{x>1} rho_w(x) cos(Phi(x) + gamma ln r) dx
                                                      = (2/pi) integral_0^inf cos(Theta(w)) / cosh w dw,   x = cosh w,
Theta = 2 pi [ 2 d (sinh w - w cosh w + cosh w ln r) - C + (C + 1/4)(2/pi) arcsin(1/cosh w) - r0 ].
dTheta/dw = 4 pi d sinh w (ln r - w) + ...: TWO critical points, w = ln r (the wave of F33.19) and the end w = 0.  They merge as
r -> 1.  The plain formula (one stationary point, amplitude ~ (x*^2 - 1)^(-1/4)) blows up there; the integral itself does not.
"Uniform" here = the integral done exactly (quadrature).  Its leading form for small ln r is an incomplete Airy integral
    K ~ (2/pi) Re e^{i Theta(0)} (4 pi d)^(-1/3) J(a),   J(a) = int_0^inf exp(i (a s^2/2 - s^3/3)) ds,   a = ln r (4 pi d)^(1/3).
The script treats K_exact(d) on the scan d = 4 .. 9 (step 1/16) exactly as the measurement is treated (cubic trend removed,
fit at the fixed frequency r - 1/r) and compares with the plain formula treated the same way.
Result = "uniform / plain": size ratio and phase shift, to be compared with the measured (wave / plain formula).
Nothing is fitted.  Output: results/exp33_theory/tw8_slow_pairs.txt
"""
import math
from pathlib import Path
import numpy as np
import tw_core as tw

OUT = Path(__file__).resolve().parent
out = []
def pr(s=""):
    print(s, flush=True); out.append(s)

def theta(w, d, lnr, C, cond, r0=True):
    x = np.cosh(w)
    r0v = np.arctan(math.pi / (2 * np.log(2 * cond * d * x))) / tw.TWO_PI if r0 else 0.0
    return tw.TWO_PI * (2 * d * (np.sinh(w) - w * x + x * lnr) - C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / x) - r0v)

W = np.linspace(0.0, 6.0, 240001)
TAPER = np.where(W < 5.0, 1.0, 0.5 * (1 + np.cos(math.pi * (W - 5.0))))
def K_exact(d, r, C, cond, lo=0.0):
    """lo > 0: the integral starts at w = lo with a smooth switch-on (no end point): only the stationary point is left."""
    th = theta(W, d, math.log(r), C, cond)
    f = (2 / math.pi) * np.cos(th) / np.cosh(W) * TAPER
    h = W[1] - W[0]
    return float(h * (f.sum() - 0.5 * (f[0] + f[-1])))

def K_plain(d, r, C, cond):
    xs = (r + 1 / r) / 2
    r0v = math.atan(math.pi / (2 * math.log(2 * cond * d * xs))) / tw.TWO_PI
    phi = -C + (C + 0.25) * (2 / math.pi) * math.asin(1 / xs) - r0v - 0.125
    return (math.sqrt(2) / math.pi) / (math.sqrt(d) * xs * (xs * xs - 1) ** 0.25) * math.cos(tw.TWO_PI * (d * (r - 1 / r) + phi))

def detr(d, v):
    u = (d - d.mean()) / (d.max() - d.min())
    return v - np.polyval(np.polyfit(u, v, 3), u)

def fit(d, y, f):
    A = np.vstack([np.cos(tw.TWO_PI * f * d), np.sin(tw.TWO_PI * f * d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return math.hypot(co[0], co[1]), (math.atan2(-co[1], co[0]) / tw.TWO_PI) % 1.0, 1 - np.var(y - A @ co) / np.var(y)

FAMS = {"zeta": (1, 7 / 8, (4.0, 10.0)), "chi3": (3, 1 / 8, (4.0, 9.0)), "chi4": (4, 1 / 8, (4.0, 9.0)), "chi7": (7, 1 / 8, (4.0, 9.0)),
        "chi12": (12, -1 / 8, (4.0, 9.0)), "chi5": (5, -1 / 8, (4.0, 9.0)), "chi8p": (8, -1 / 8, (4.0, 9.0)), "chi8m": (8, 1 / 8, (4.0, 9.0))}
# measured (wave / plain formula) from FINDINGS F33.19 - F33.26: (size ratio or None, phase off in cycles)
CASES = [("zeta", 2, 1, (0.65, -0.005), "single wave of 2 (for reference; phase for an infinite matrix)"),
         ("zeta", 3, 2, (None, -0.002), "pair 3/2"), ("zeta", 5, 3, (None, -0.004), "pair 5/3"),
         ("chi4", 5, 3, (None, +0.014), "pair 5/3"), ("chi3", 5, 2, (None, +0.008), "pair 5/2"),
         ("chi12", 7, 5, (0.78, +0.026), "pair 7/5 (F33.22)"),
         ("chi8p", 7, 5, (0.73, +0.032), "pair 7/5 (F33.26)"), ("chi8p", 5, 3, (0.63, +0.069), "pair 5/3 (F33.26)"),
         ("chi7", 3, 2, (None, +0.057), "pair 3/2 (sign of the offset not recorded)"), ("chi7", 4, 3, (None, 0.22), "pair 4/3 (sign not recorded)"),
         ("chi5", 4, 3, (None, 0.36), "pair 4/3 (sign not recorded)"),
         ("chi7", 5, 4, (None, None), "pair 5/4 (rhythm 0.45; not in the formula of exp33p)"),
         ("chi7", 6, 5, (None, None), "ratio 6/5 (rhythm 0.367; near the unexplained slow wave 0.35)"),
         ("chi7", 13, 11, (None, None), "pair 13/11 (rhythm 0.336)"),
         ("chi5", 9, 7, (None, None), "pair 9/7 (rhythm 0.508; chi5 slow wave near 0.46)"),
         ("chi8p", 9, 7, (None, None), "pair 9/7 (rhythm 0.508; chi8p slow wave near 0.55)")]
pr("Pair waves close to the end: the exact model integral ('uniform') against the plain stationary-phase formula, both treated like the measurement")
pr("(scan d1..d2 step 1/16, cubic trend removed, fit at the fixed frequency r - 1/r).  a = ln r (4 pi d)^(1/3) at mid-scan measures how far the two critical points are apart.")
pr("")
pr("  family  ratio   rhythm   x*      a     plain: share   | uniform/plain: size   phase shift   share of the uniform curve at this rhythm | measured/plain: size   phase off   what")
for fam, q1, q2, (ms, mp), what in CASES:
    cond, C, (d1, d2) = FAMS[fam]
    r = q1 / q2
    f = r - 1 / r
    ds = np.arange(d1, d2 + 1e-9, 1 / 16)
    ke = detr(ds, np.array([K_exact(d, r, C, cond) for d in ds]))
    kp = detr(ds, np.array([K_plain(d, r, C, cond) for d in ds]))
    ae, pe, se = fit(ds, ke, f)
    ap, pp, sp = fit(ds, kp, f)
    a_par = math.log(r) * (4 * math.pi * 0.5 * (d1 + d2)) ** (1 / 3)
    pr("  %-6s  %2d/%-2d   %.3f   %.4f  %.2f     %5.1f%%        |        %.2f            %+.3f              %5.1f%%                         |   %s        %s   %s"
       % (fam, q1, q2, f, (r + 1 / r) / 2, a_par, 100 * sp, ae / ap, tw.cyc(pe - pp), 100 * se,
          ("%.2f" % ms) if ms is not None else " -- ", ("%+.3f" % mp) if mp is not None else "  --  ", what))
pr("")
pr("The same without the end point (integral started smoothly at w = 0.35 ln r .. 0.7 ln r): the stationary point alone")
W0 = W.copy()
for fam, q1, q2 in (("chi12", 7, 5), ("chi8p", 7, 5), ("chi7", 4, 3), ("chi5", 4, 3), ("zeta", 3, 2)):
    cond, C, (d1, d2) = FAMS[fam]
    r = q1 / q2; f = r - 1 / r; lr = math.log(r)
    ds = np.arange(d1, d2 + 1e-9, 1 / 16)
    sw_ = np.clip((W0 - 0.35 * lr) / (0.35 * lr), 0, 1); sw_ = sw_ * sw_ * (3 - 2 * sw_)
    def Kc(d):
        th = theta(W0, d, lr, C, cond)
        g = (2 / math.pi) * np.cos(th) / np.cosh(W0) * TAPER * sw_
        return float((W0[1] - W0[0]) * g.sum())
    kc = detr(ds, np.array([Kc(d) for d in ds]))
    kp = detr(ds, np.array([K_plain(d, r, C, cond) for d in ds]))
    ac, pc, sc = fit(ds, kc, f); ap, pp, sp = fit(ds, kp, f)
    pr("  %-6s %d/%d: stationary point alone / plain: size %.2f, phase shift %+.3f" % (fam, q1, q2, ac / ap, tw.cyc(pc - pp)))
(OUT / "tw8_slow_pairs.txt").write_text("\n".join(out) + "\n")
