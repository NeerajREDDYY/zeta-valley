"""T7: a formal 'Airy-smoothed arcsine law' for the share of eps by height, against the measured shares.
Model density of eps per unit of tau = t/(2 pi c) (GUESS, see report T7.5):
      D(tau) = pi |Z|^(1/2) Ai(Z)^2 / ( |sin th| (tau/2) ),
with th and Z of the uniform formula (UA') for the prolate index n = 4:
      cos th = (tau + kappa_4/(gamma tau))/2,  (4/3) Z^(3/2) = gamma * integral of th from tau to tau_tp  (Z < 0 above tau_tp).
D is the squared size of the recessive (Airy Ai) solution; far above the edge Ai^2 averages to 1/(2 pi sqrt|Z|) and D becomes
the arcsine density 2/(tau^2 sqrt(1 - 4/tau^2)).
Measured shares: t7_ground_c*_N*.txt (this folder) and results/exp28/summary.json.   Output: t7_share_airy.txt
"""
import math, json
import numpy as np
from scipy.special import airy
out = open("results/exp25_theory/t7_share_airy.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
xs = (0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 2.0, 3.0, 5.0)
meas = {13: ("N = 1920", [0.00041, 0.01338, 0.10573, 0.22255, 0.25429, 0.33838, 0.41975, 0.51229, 0.65283, 0.77652, 0.87005]),
        20: ("N = 1920", [0.00005, 0.00399, 0.12350, 0.24839, 0.32370, 0.42416, 0.50120, 0.56846, 0.68208, 0.79189, 0.87675]),
        30: ("N = 1440", [0.00000, 0.00181, 0.14016, 0.22031, 0.28327, 0.40717, 0.47890, 0.54862, 0.66761, 0.78101, 0.87154])}
S = json.load(open("results/exp28/summary.json"))
ax = S["A_curve_x"]
for c in (5, 8, 40, 50):
    row = S["A_curve_share_below_x"][str(c)]
    meas[c] = ("exp. 28", [row[ax.index(x)] if x in ax else float("nan") for x in xs])
pr("Share of eps from zeros below x * 4 pi c:  model (Airy-smoothed arcsine, n = 4)  |  measured  |  plain arcsine law")
for c in (5, 8, 13, 20, 30, 40, 50, 100, 250):
    gam = 2 * math.pi * c; n = 4
    kap = (2 * n + 1) - (n * n + n + 1.5) / (2 * gam); kh = kap / gam
    ttp = 1 + math.sqrt(1 - kh)
    lo, hi = 1.0, 12.0
    M = int(400 * gam * (hi - lo) / (2 * math.pi)) + 20000
    tau = np.linspace(lo, hi, M + 1); h = tau[1] - tau[0]
    u = (tau + kh / tau) / 2
    ang = np.where(u < 1, np.arccos(np.minimum(u, 1)), np.arccosh(np.maximum(u, 1)))
    cumang = np.concatenate([[0], np.cumsum(0.5 * (ang[1:] + ang[:-1]) * h)])
    itp = np.searchsorted(tau, ttp)
    base = np.interp(ttp, tau, cumang)
    I = np.abs(cumang - base)
    Z = (0.75 * gam * I) ** (2 / 3.0) * np.where(tau < ttp, 1.0, -1.0)
    sn = np.sqrt(np.abs(1 - u * u))
    sn = np.maximum(sn, 1e-12)
    Ai = airy(Z)[0]
    D = math.pi * np.sqrt(np.abs(Z)) * Ai ** 2 / (sn * tau / 2)
    # the density is finite at the turning point (|Z|^(1/2)/sn -> (gamma/2)^(1/3)); patch the few grid points next to it
    near = np.abs(tau - ttp) < 3 * h
    D[near] = math.pi * (gam / 2) ** (1 / 3.0) * Ai[near] ** 2 / (tau[near] / 2)
    cum = np.concatenate([[0], np.cumsum(0.5 * (D[1:] + D[:-1]) * h)])
    total = cum[-1] + math.asin(2 / hi)
    share = lambda x: float(np.interp(2 * x, tau, cum) / total)
    mrow = meas.get(c)
    pr("c = %d  (turning point at x = %.4f; measured: %s)" % (c, ttp / 2, mrow[0] if mrow else "none"))
    pr("      x:        " + "  ".join("%7.2f" % x for x in xs))
    pr("      model:    " + "  ".join("%7.4f" % share(x) for x in xs))
    if mrow:
        pr("      measured: " + "  ".join("%7.4f" % v for v in mrow[1]))
    pr("      arcsine:  " + "  ".join("%7.4f" % (2 / math.pi * math.acos(1 / x) if x > 1 else 0) for x in xs))
