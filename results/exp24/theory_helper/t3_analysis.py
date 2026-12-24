"""T3 analysis: accuracy of the asymptotic formula against the exact prolate guess, and of the
prolate guess against the measured ground state, across cut-offs."""
import json
import math
import sys

import mpmath as mp
import numpy as np
from scipy.interpolate import CubicSpline

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi, load_runs

mp.mp.dps = 60
runs = load_runs()
Xi0 = Xi(0)
CS = [5, 8, 13, 20, 30, 40, 50]
S = [0.5, 1, 2, 4, 6, 8, 10, 11, 11.5, 12]


def phi_of(s):
    return np.arcsin(np.minimum(np.asarray(s, float) / (4 * math.pi), 1.0))


def F(s):
    p = phi_of(s)
    return 2 * math.pi * (np.cos(p) - 1 + p * np.sin(p))


def f1(s, n=4):
    p = phi_of(s)
    return -(n + 0.5) * np.log(np.cos(p / 2)) - 0.5 * np.log(np.cos(p))


def interp(s, v, at):
    cs = CubicSpline(s, v)
    return [float(cs(x)) if x <= s[-1] else float("nan") for x in at]


tab = {k: {} for k in ("R0", "R4", "argR4", "B", "A", "meas", "measB", "measN")}
beta = {}
for c in CS:
    T = json.load(open(HERE / ("t3_c%d.json" % c)))
    sub = T["sub"]
    rows = [r for r in T["rows"] if r["j"] % sub == 0]
    Ns = sorted(runs[c])
    d = runs[c][Ns[-1]]
    d2 = runs[c][Ns[0]]
    xi, L = d["xi"], d["L"]
    r0 = rows[0]
    R0_0 = mp.mpc(r0["R0_re"], r0["R0_im"]); R4_0 = mp.mpc(r0["R4_re"], r0["R4_im"])
    A0 = mp.mpf(r0["A_re"]); B0 = mp.mpf(r0["B_re"])
    s, lR0, lR4, aR4, lB, lA, lm, lm2 = [], [], [], [], [], [], [], []
    for r in rows[1:]:
        j = r["j"] // sub
        t = 2 * mp.pi * j / L
        sv = float(t) / c
        if sv > 12.3 or j > Ns[0]:
            break
        X = Xi(t) / Xi0
        R0 = mp.mpc(r["R0_re"], r["R0_im"]) / R0_0
        R4 = mp.mpc(r["R4_re"], r["R4_im"]) / R4_0
        gB = mp.mpf(r["B_re"]) / B0 / X
        gA = mp.mpf(r["A_re"]) / A0 / X
        gm = (-1) ** j * xi[j] / xi[0] / X
        gm2 = (-1) ** j * d2["xi"][j] / d2["xi"][0] / X
        if min(gB, gA, gm, gm2) <= 0:
            break
        s.append(sv)
        lR0.append(float(mp.log(abs(R0)))); lR4.append(float(mp.log(abs(R4)))); aR4.append(float(mp.arg(R4)))
        lB.append(float(mp.log(gB))); lA.append(float(mp.log(gA))); lm.append(float(mp.log(gm)))
        lm2.append(float(mp.log(gm2)))
    s = np.array(s)
    cF = c * F(s)
    tab["R0"][c] = interp(s, (np.array(lR0) - cF - f1(s, 0)) * c, S)
    tab["R4"][c] = interp(s, (np.array(lR4) - cF - f1(s, 4)) * c, S)
    tab["argR4"][c] = interp(s, np.array(aR4), S)
    tab["B"][c] = interp(s, (np.array(lB) - cF - f1(s, 4)) * c, S)
    tab["A"][c] = interp(s, (np.array(lB) - np.array(lA)), S)
    tab["meas"][c] = interp(s, (np.array(lm) - cF - f1(s, 4)), S)
    tab["measB"][c] = interp(s, (np.array(lm) - np.array(lB)), S)
    tab["measN"][c] = interp(s, (np.array(lm2) - np.array(lm)), S)
    t = s * c
    k = min(6, len(t))
    beta[c] = (float(np.mean((np.array(lm) - np.array(lB))[:k] / t[:k] ** 2)),
               float(np.mean((np.array(lm2) - np.array(lm))[:k] / t[:k] ** 2)), Ns)

names = {
    "R0": "c * ( ln|R_0(t)/R_0(0)| - c F - f1[n=0] )   single prolate function n = 0 against its Hermite limit",
    "R4": "c * ( ln|R_4(t)/R_4(0)| - c F - f1[n=4] )   single prolate function n = 4",
    "argR4": "phase of R_4(t)/R_4(0) in radians (formula: 0)",
    "B": "c * ( ln G_B - c F - f1 )   prolate guess on the window (model B) against the two-term formula",
    "A": "ln G_B - ln G_A   (window guess against full Mellin transform)",
    "meas": "ln G_measured - c F - f1   (largest N)",
    "measB": "ln G_measured - ln G_B   (largest N)",
    "measN": "ln G_measured(small N) - ln G_measured(large N)",
}
for k in ("R0", "R4", "argR4", "B", "A", "meas", "measB", "measN"):
    print(names[k])
    print("    c  " + "".join("   s=%-7g" % x for x in S))
    for c in CS:
        print(" %4d  " % c + "".join(" %10.3e" % v for v in tab[k][c]))
    print()
print("low heights: ln(G_meas/G_B) = beta t^2;  and N-dependence ln(G_smallN/G_largeN) = betaN t^2")
for c in CS:
    b, bN, Ns = beta[c]
    print(" c=%3d  beta = %.3e   beta*c = %.3e  beta*c*ln c = %.3e | betaN = %.3e  (N = %d against %d)  betaN/beta = %.3f" % (
        c, b, b * c, b * c * math.log(c), bN, Ns[0], Ns[1], bN / b))
