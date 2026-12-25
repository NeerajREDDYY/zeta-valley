"""Experiment 33, part 5: do the waves of rho(c) come from the zeta zeros just above the end?

    PYTHONPATH=src ./.venv/bin/python experiments/exp33c_zero_model.py [cmin cmax]

A second idea, made AFTER the registered guess of F33 failed.  Nothing is fitted.
Known pieces: (1) the lowest eigenvalue is a sum of one amount per zeta zero, |F(gamma)|^2 (exact, experiment 28);
(2) above the end 4 pi c the zeros of F sit at ring position n + m(x) (level formula F29.7), so
    F(gamma_k) = envelope x sin(pi d_k),   d_k = gamma_k ln c / (2 pi) - k - m(x_k),  x_k = gamma_k / (4 pi c);
(3) on average the share of the eigenvalue below the height x is (2/pi) arcsec(x) (arcsec law, experiment 28), which
    fixes the envelope.
So   rho(c) / (its smooth part)  should be close to
    P(c) = sum over zeros above the end of  w_k * 2 sin^2(pi d_k),
    w_k = (2/pi) [arcsec(b_k) - arcsec(a_k)],  (a_k, b_k) = the cell of zero k (half-way to its neighbours, in x),
whose average is 1.  When the zeros just above the end sit on the zeros of F (d_k near a whole number) the
eigenvalue is small; when they sit half-way it is large.  Found in the same first look: the strength delta of the
extra factor goes with the other part of the same sum, S(c) = sum w_k sin(2 pi d_k).
Output: results/exp33/zero_model.txt, .json (P(c) on the grid of results/exp33/limits.json and the correlation with rho)
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

from zv.zeros import load_zeros_float

ROOT = Path(__file__).resolve().parents[1] / "results"
out = []


def pr(s=""):
    print(s, flush=True)
    out.append(s)


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def m_level(c, x, t):
    r0 = math.atan(math.pi / (2 * math.log(t / (2 * math.pi)))) / (2 * math.pi)
    return 2 * c * lead(x) - 9 / (4 * math.pi) * math.asin(1 / x) + r0


G = load_zeros_float(4000)


def P(c, xmax=40.0):
    T = 4 * math.pi * c
    L = math.log(c)
    k0 = int(np.searchsorted(G, T))            # first zero above the end has index k0 (0-based), number k0 + 1
    tot = 0.0
    parts = []
    for i in range(k0, len(G) - 1):
        g = G[i]
        x = g / T
        if x > xmax:
            break
        lo = max(1.0, 0.5 * (G[i - 1] + g) / T) if i > 0 else 1.0
        if i == k0:
            lo = 1.0
        hi = 0.5 * (g + G[i + 1]) / T
        w = (2 / math.pi) * (math.acos(1 / hi) - math.acos(1 / lo))
        d = g * L / (2 * math.pi) - (i + 1) - m_level(c, x, g)
        a = w * 2 * math.sin(math.pi * d) ** 2
        tot += a
        parts.append((x, d, w, a))
    return tot, parts


def SC(c, xmax=40.0):
    """The other two sums over the same zeros: S = sum w sin(2 pi d), C = sum w cos(2 pi d).  P = (sum w) - C."""
    tot, parts = P(c, xmax)
    return (tot, sum(w * math.sin(2 * math.pi * d) for x, d, w, a in parts),
            sum(w * math.cos(2 * math.pi * d) for x, d, w, a in parts))


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "predict":      # predict cmin cmax step name : no measured value is read
        cmin, cmax, step = float(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
        cs = np.arange(cmin, cmax + 1e-9, step)
        rows = [SC(c) for c in cs]
        path = ROOT / "exp33" / ("zero_model_prediction_%s.json" % sys.argv[5])
        path.write_text(json.dumps({"c": cs.tolist(), "P": [r[0] for r in rows], "S": [r[1] for r in rows], "C": [r[2] for r in rows]}, indent=1))
        print("prediction for %d cut-offs from %g to %g written to %s" % (len(cs), cs[0], cs[-1], path.name))
        print("   highest P at c = %s;  lowest P at c = %s" % (", ".join("%.4f" % cs[i] for i in np.argsort([-r[0] for r in rows])[:4]),
                                                              ", ".join("%.4f" % cs[i] for i in np.argsort([r[0] for r in rows])[:4])))
        sys.exit(0)
    cmin = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
    cmax = float(sys.argv[2]) if len(sys.argv) > 2 else 7.5
    tag = sys.argv[3] if len(sys.argv) > 3 else ""
    lim = json.load(open(ROOT / "exp33" / "limits.json"))
    cs = np.array(sorted(float(k) for k in lim if cmin - 1e-9 <= float(k) <= cmax + 1e-9))
    rho = np.array([lim["%g" % v]["rho_inf"] for v in cs])
    dl = np.array([lim["%g" % v]["delta_inf"] for v in cs])
    rows = np.array([SC(c) for c in cs])
    p, sS = rows[:, 0], rows[:, 1]
    pr("cut-offs %g to %g (%d values).  P(c): mean %.3f, smallest %.3f, largest %.3f" % (cs[0], cs[-1], len(cs), p.mean(), p.min(), p.max()))
    r = rho / np.polyval(np.polyfit(cs, rho, 2), cs)
    dd = dl - np.polyval(np.polyfit(cs, dl, 2), cs)
    cc = float(np.corrcoef(r, p)[0, 1])
    cd = float(np.corrcoef(dd, sS)[0, 1])
    pr("rho divided by its slow trend: smallest %.3f, largest %.3f, rms about 1: %.3f;   P(c): rms about its mean: %.3f" % (r.min(), r.max(), r.std(), p.std()))
    pr("correlation of rho/trend with P = sum w 2 sin^2(pi d):          %+.3f" % cc)
    pr("correlation of delta (minus its slow trend) with S = sum w sin(2 pi d): %+.3f" % cd)
    pr("cross checks: rho/trend with S: %+.3f;  delta with P: %+.3f" % (float(np.corrcoef(r, sS)[0, 1]), float(np.corrcoef(dd, p)[0, 1])))
    pr("")
    pr("     c      rho    rho/trend    P(c)     delta    S(c)")
    for i, c in enumerate(cs):
        pr("  %7.4f  %6.3f    %6.3f    %6.3f    %6.3f   %+6.3f" % (c, rho[i], r[i], p[i], dl[i], sS[i]))
    (ROOT / "exp33" / ("zero_model%s.json" % tag)).write_text(json.dumps(
        {"c": cs.tolist(), "rho": rho.tolist(), "rho_over_trend": r.tolist(), "P": p.tolist(), "delta": dl.tolist(), "S": sS.tolist(),
         "correlation_rho_P": cc, "correlation_delta_S": cd}, indent=1))
    (ROOT / "exp33" / ("zero_model%s.txt" % tag)).write_text("\n".join(out) + "\n")
