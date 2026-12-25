"""Task 1, check A: the first-order wave as an INTEGRAL, against the stationary-phase formula of F33.19.

K_q(c) = integral over x > 1 of rho_w(x) cos( Phi(x) + gamma ln q ) dx
       = (2/pi) integral_0^inf cos(Theta(w)) / cosh(w) dw,   x = cosh w,
Theta = 2 pi [ 2c (g(x) + x ln q) - C + (C + 1/4)(2/pi) arcsin(1/x) - r0(x) ].
Formula (F33.19):  A(x*, c) cos(2 pi [c (q - 1/q) + phi(x*)]),  x* = (q + 1/q)/2.
The integral has a SECOND critical point, the end x = 1 (w = 0, where dTheta/dw = 0 because dx/dw = 0):
    end wave = (2/pi) (1/2) sqrt(2 pi / Theta_ww(0)) cos(Theta(0) + pi/4),  Theta_ww(0) = 4 pi c ln q,
    Theta(0) = 2 pi [ 2 c ln q + 1/4 - r0 ]        (frequency 2 ln q in c: the failed first guess of F33.3).
Output: results/exp33_theory/tw1_integral_check.txt
"""
import math
import sys
from pathlib import Path

import numpy as np

import tw_core as tw

OUT = Path(__file__).resolve().parent
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def theta(w, c, lnq, C):
    x = np.cosh(w)
    gam = 4 * math.pi * c * x
    return tw.TWO_PI * (2 * c * (tw.g_of(x) + x * lnq) - C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / x) - tw.r0_of(gam))


def K_exact(c, lnq, C=7 / 8, wmax=6.0, n=400001):
    """Direct quadrature with a smooth taper at wmax (the far end has no critical point)."""
    w = np.linspace(0.0, wmax, n)
    th = theta(w, c, lnq, C)
    taper = np.where(w < wmax - 1, 1.0, 0.5 * (1 + np.cos(math.pi * (w - (wmax - 1)))))
    f = (2 / math.pi) * np.exp(1j * th) / np.cosh(w) * taper
    h = w[1] - w[0]
    return complex(h * (f.sum() - 0.5 * (f[0] + f[-1])))


def K_sp(c, q, C=7 / 8):
    xs = (q + 1 / q) / 2
    return tw.amp_sp(xs, c) * np.exp(1j * tw.TWO_PI * (c * (q - 1 / q) + tw.phase_const(xs, c, C)))


def K_end(c, q, C=7 / 8):
    lnq = math.log(q)
    r0 = math.atan(math.pi / (2 * math.log(2 * c))) / tw.TWO_PI
    return (1 / math.pi) * math.sqrt(1 / (2 * c * lnq)) * np.exp(1j * (tw.TWO_PI * (2 * c * lnq + 0.25 - r0) + math.pi / 4))


if __name__ == "__main__":
    pr("Check A: K_q(c) by direct quadrature against (stationary point) and (stationary point + end point).  zeta, C = 7/8.")
    pr("   q      c     |K| exact   |K| s.p.   ratio    phase diff (cycles)   | with end term: ratio  phase diff")
    for q in (2, 3, 4, 5, 1.5, 1.4, 4 / 3, 1.25):
        for c in (5.0, 7.0, 10.0, 30.0, 100.0):
            ke = K_exact(c, math.log(q))
            ks = K_sp(c, q)
            kb = ks + K_end(c, q)
            pr("  %5.3f %6.1f   %.5f    %.5f   %.3f      %+.4f             |   %.3f   %+.4f"
               % (q, c, abs(ke), abs(ks), abs(ke) / abs(ks), tw.cyc(np.angle(ke / ks) / tw.TWO_PI), abs(ke) / abs(kb), tw.cyc(np.angle(ke / kb) / tw.TWO_PI)))
    pr("")
    pr("Fit of the exact K_q(c) on a fine grid with the two frequencies q - 1/q and 2 ln q (amplitudes x sqrt(c)):")
    for q, (c1, c2) in ((2, (4, 12)), (2, (20, 60)), (3, (4, 12)), (3, (20, 60)), (4, (4, 12)), (1.5, (4, 12)), (1.4, (4, 12)), (1.4, (20, 60))):
        cs = np.arange(c1, c2 + 1e-9, 1 / 32)
        k = np.array([K_exact(c, math.log(q), n=120001).real for c in cs])
        fr = [q - 1 / q, 2 * math.log(q)]
        res, rms = tw.fit_waves(cs, k, fr, order=1)
        xs = (q + 1 / q) / 2
        cm = 0.5 * (c1 + c2)
        a_sp = tw.amp_sp(xs, 1.0)
        a_end = (1 / math.pi) * math.sqrt(1 / (2 * math.log(q)))
        ph_sp = tw.phase_const(xs, cm) % 1.0
        r0 = math.atan(math.pi / (2 * math.log(2 * cm))) / tw.TWO_PI
        ph_end = (0.25 - r0 + 0.125) % 1.0
        pr("  q = %5.3f, c = %g..%g:  wave q-1/q: amp %.4f (formula %.4f, ratio %.3f), phase %.4f (formula %.4f, diff %+.4f);"
           "  end wave 2 ln q = %.3f: amp %.4f (formula %.4f, ratio %.3f), phase diff %+.4f;  residual rms %.5f"
           % (q, c1, c2, res[fr[0]][0], a_sp, res[fr[0]][0] / a_sp, res[fr[0]][1], ph_sp, tw.cyc(res[fr[0]][1] - ph_sp),
              fr[1], res[fr[1]][0], a_end, res[fr[1]][0] / a_end, tw.cyc(res[fr[1]][1] - ph_end), rms))
    (OUT / "tw1_integral_check.txt").write_text("\n".join(out) + "\n")
