"""T7: zero errors near the edge from the uniform phase formula, with no fitted number and without eps.

Prediction (formal): the smooth count of zeros of F is N_zeta(t) - Phi(Z(t))/pi (formula (T7.4)), so zero number k of F
sits above its zeta zero by about
        (t_k - gamma_k) / gap_k  ~  Phi(Z(gamma_k)) / pi,        gap_k = 2 pi / ln(gamma_k / 2 pi),
Phi(Z) = arctan(Ai(Z)/Bi(Z)),  Z from the exact characteristic angle with kappa = 9 (index 4), turning point 4 pi c - 4.5.
Far below the edge Phi ~ (1/2) exp(-(4/3) Z^(3/2)) = (1/2) exp(-2 c H_2).
Input (read only): stored zeros of F (results/exp29/levels_N480.json, results/exp24/runs), data/zeros_3000.txt.
Output: t7_errlaw.txt
"""
import json, math
from pathlib import Path
import numpy as np
from scipy.special import airy
from scipy.integrate import quad
ROOT = Path(".")
out = open(ROOT / "results/exp25_theory/t7_errlaw.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
zz = np.array([float(l.split()[-1]) for l in open(ROOT / "data/zeros_3000.txt") if l.strip() and not l.startswith("#")])

def PhiZ(t, c, kappa=9.0):
    g = 2 * math.pi * c; tau = t / g
    U = lambda u: (u + kappa / (g * u)) / 2
    ttp = 1 + math.sqrt(1 - kappa / g)
    if tau >= ttp:
        zeta = (g / 2) * quad(lambda u: math.acosh(max(U(u), 1.0)), ttp, tau, limit=200)[0]
        Z = -(1.5 * zeta) ** (2 / 3)
        ai, _, bi, _ = airy(Z); ph = math.atan2(ai, bi)
        if Z < -2: ph += math.pi * round((zeta + math.pi / 4 - ph) / math.pi)
        return ph, Z
    zeta = (g / 2) * quad(lambda u: math.acos(min(U(u), 1.0)), tau, ttp, limit=200)[0]
    Z = (1.5 * zeta) ** (2 / 3)
    if Z > 25: return 0.5 * math.exp(-2 * zeta), Z
    ai, _, bi, _ = airy(Z)
    return math.atan2(ai, bi), Z

def load():
    runs = {}
    big = json.loads((ROOT / "results/exp29/levels_N480.json").read_text())["levels"]
    for c in (5, 8, 13, 20):
        runs[c] = np.sort(np.array([float(v) for v in big[str(c)]]))
    for c in (30, 40, 50):
        path = next((ROOT / "results/exp24/runs").glob("c%d_N*.json" % c))
        d = json.loads(path.read_text())
        z = np.sort(np.array([float(s) for s in d["all_zeros_of_transform"]]))
        runs[c] = z[z > 0]
    return runs

pr("Zero errors near the edge: measured (t_k - gamma_k)/gap_k against Phi(Z(gamma_k))/pi, no fitted number.")
for c, z in load().items():
    R = 4 * math.pi * c
    pr("")
    pr("c = %d (4 pi c = %.1f, turning point %.1f)" % (c, R, R - 4.5))
    pr("     k    gamma_k     x        Z      measured err/gap    predicted Phi/pi    ratio measured/predicted")
    rows = []
    for k in range(min(len(z), len(zz))):
        g = zz[k]
        if g > R + 3: break
        gap = 2 * math.pi / math.log(g / (2 * math.pi))
        err = (z[k] - g) / gap
        ph, Z = PhiZ(g, c)
        pred = ph / math.pi
        if pred > 3e-7 and abs(err) > 1e-7:
            rows.append((k + 1, g, g / R, Z, err, pred))
    for r in rows[-min(len(rows), 22):]:
        pr("  %4d  %9.3f  %6.4f  %7.3f    %+11.3e        %10.3e          %6.2f" % (r + (r[4] / r[5],)))
    ra = np.array([r[4] / r[5] for r in rows if 3e-6 < r[5] < 0.3])
    if len(ra):
        pr("  ratio measured/predicted for predictions between 3e-6 and 0.3: %d zeros, geometric mean %.2f, smallest %.2f, largest %.2f"
           % (len(ra), float(np.exp(np.mean(np.log(np.abs(ra))))), ra.min(), ra.max()))
    # last zero with error below 1 % of the gap: measured and predicted
    meas = [r for r in rows if abs(r[4]) < 0.01]
    last_meas = None
    for k in range(min(len(z), len(zz))):
        g = zz[k]; gap = 2 * math.pi / math.log(g / (2 * math.pi))
        if abs(z[k] - g) / gap > 0.01: break
        last_meas = (k + 1, g)
    last_pred = None
    for k in range(len(zz)):
        g = zz[k]
        if g > R + 3: break
        if PhiZ(g, c)[0] / math.pi > 0.01: break
        last_pred = (k + 1, g)
    pr("  last zero with error below 1%% of the gap: measured number %s (height %.1f); predicted number %s (height %.1f)"
       % (last_meas[0], last_meas[1], last_pred[0], last_pred[1]))
