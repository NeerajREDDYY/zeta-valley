"""T8: the extra factor exp(kappa_c s^2) between the measured ground state and the prolate guess (model B),
as a function of the matrix size N, with all stored sizes; extrapolation to N = infinity.
For every stored run:  kappa_N = mean over ring modes with s = t/c < 3 of [ln G_meas(N) - ln G_B] / s^2
(the same definition as results/exp24/theory_helper/t1_Ndep.py), and rho_N = eps_N / delta_4.
Extrapolation: (i) Aitken on three sizes in ratio 2;  (ii) least squares y = y_inf + a N^(-p) on the larger sizes.
Read-only use of stored runs.  Output: t8_kappa_N.txt
"""
import glob, json, re, sys, math
import mpmath as mp
import numpy as np
sys.path.insert(0, "results/exp25_theory")
from common import Xi

ROOT = "results/"
mp.mp.dps = 60
out = open(ROOT + "exp25_theory/t8_kappa_N.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

runs = {}
def add(path, c, N, d, src):
    xi = d.get("xi", d.get("xi_unit")); eps = d.get("smallest_eigenvalue", d.get("eps"))
    bits = int(d.get("prec_bits", 0) or 0)
    old = runs.setdefault(c, {}).get(N)
    if old is None or bits > old["bits"]:
        runs[c][N] = dict(xi=xi, eps=mp.mpf(eps), bits=bits, src=src)
for pat, src in (("exp19/runs/c*_N*.json", "exp19"), ("exp24/theory_helper/extraN_c*_N*.json", "exp24h"),
                 ("exp25/runs/c*_N*.json", "exp25"), ("exp28/runs/gs_c*_N*.json", "exp28")):
    for path in sorted(glob.glob(ROOT + pat)):
        m = re.search(r"c(\d+)_N(\d+)", path)
        c, N = int(m.group(1)), int(m.group(2))
        add(path, c, N, json.load(open(path)), src)

Xi0 = Xi(0)
summary = {}
for c in (5, 8, 13, 20, 30, 40, 50):
    T = json.load(open(ROOT + "exp24/theory_helper/t3_c%d.json" % c))
    sub = T["sub"]
    rows = {r["j"] // sub: r for r in T["rows"] if r["j"] % sub == 0}
    B0 = mp.mpf(rows[0]["B_re"]); d4 = mp.mpf(T["delta4"])
    L = mp.log(c)
    js = [j for j in range(1, 400) if float(2 * mp.pi * j / L) / c < 3.0]
    jbig = {S: int(round(S * c * float(L) / (2 * math.pi))) for S in (6.0, 9.0, 11.0)}
    X = {j: Xi(2 * mp.pi * j / L) / Xi0 for j in js + list(jbig.values())}
    Nstar = 2 * c * float(L)
    pr("c = %d   (N* = 2 c ln c = %.0f; %d ring modes with s < 3)" % (c, Nstar, len(js)))
    pr("      N    N/N*   source   eps/delta_4     kappa(s<3)     kappa at s=6    s=9      s=11      spread of kappa over the s<3 modes")
    tab = []
    for N in sorted(runs[c]):
        d = runs[c][N]
        xi = [mp.mpf(x) for x in d["xi"][: max(jbig.values()) + 2]]
        if N < max(js) + 1:
            continue
        def dl(j):
            gm = (-1) ** j * xi[j] / xi[0] / X[j]
            gB = mp.mpf(rows[j]["B_re"]) / B0 / X[j]
            return float(mp.log(gm / gB))
        s2 = lambda j: (float(2 * mp.pi * j / L) / c) ** 2
        ks = [dl(j) / s2(j) for j in js]
        kap = float(np.mean(ks))
        kb = [dl(j) / s2(j) if j < N and j in rows else float("nan") for j in jbig.values()]
        rho = float(d["eps"] / d4)
        tab.append((N, rho, kap))
        pr("   %5d  %6.2f   %-7s  %10.5f    %.5e    %.4e  %.4e  %.4e    %.1e" % (N, N / Nstar, d["src"], rho, kap, kb[0], kb[1], kb[2], float(np.std(ks))))
    # extrapolations
    Ns = np.array([t[0] for t in tab], float)
    for name, col in (("eps/delta_4", 1), ("kappa(s<3)", 2)):
        y = np.array([t[col] for t in tab], float)
        res = []
        # (i) Aitken on triples N, 2N, 4N
        for i in range(len(tab)):
            for j in range(len(tab)):
                for k in range(len(tab)):
                    if abs(Ns[j] / Ns[i] - 2) < 0.01 and abs(Ns[k] / Ns[j] - 2) < 0.01:
                        d1, d2 = y[j] - y[i], y[k] - y[j]
                        if d1 != 0 and d2 != 0 and 0 < d2 / d1 < 1:
                            p = math.log(d1 / d2) / math.log(2)
                            res.append((Ns[i], Ns[k], p, y[k] - d2 * d2 / (d2 - d1)))
        for (a, b, p, yinf) in res:
            pr("     %-11s Aitken, N = %d, %d, %d:  power p = %.2f   limit = %.6g" % (name, a, 2 * a, b, p, yinf))
        # (ii) fit with fixed power p = 1 and p = 2 on the three largest sizes (least squares on two parameters)
        big = [i for i in range(len(tab)) if Ns[i] >= 1.7 * Nstar][-4:]
        for p in (1.0, 1.5, 2.0):
            A = np.vstack([np.ones(len(big)), Ns[big] ** (-p)]).T
            coef, resid = np.linalg.lstsq(A, y[big], rcond=None)[:2]
            fit = A @ coef
            pr("     %-11s fit y_inf + a/N^%.1f on N = %s:  limit = %.6g   (largest misfit %.1e)" % (
                name, p, [int(n) for n in Ns[big]], coef[0], float(np.max(np.abs(fit - y[big])))))
        summary.setdefault(c, {})[name] = (y[-1], res[-1] if res else None)
    pr("")
pr("Summary (largest stored N; last Aitken triple):")
for c in summary:
    s = summary[c]
    pr("  c = %2d   eps/delta_4: %.4f (Aitken limit %s)    kappa: %.4e (Aitken limit %s)" % (
        c, s["eps/delta_4"][0], "%.4f, p = %.2f" % (s["eps/delta_4"][1][3], s["eps/delta_4"][1][2]) if s["eps/delta_4"][1] else "none",
        s["kappa(s<3)"][0], "%.4e, p = %.2f" % (s["kappa(s<3)"][1][3], s["kappa(s<3)"][1][2]) if s["kappa(s<3)"][1] else "none"))
