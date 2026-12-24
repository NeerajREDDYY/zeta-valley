"""Experiment 26, part 2: does the "one curve" law of experiment 24 hold for Dirichlet L-functions?

Prediction tested, for a real primitive character chi of conductor q and parity a (no pole), with
d = c / q and x = t / (4 pi d), g(x) = 2 pi (x arcsin x + sqrt(1 - x^2) - 1),
f1_n(x) = -(n + 1/2) ln cos(p/2) - (1/2) ln cos p, sin p = x:

 (a') F(t)/F(0) = [Lambda(1/2+it)/Lambda(1/2)] exp(d g(x) + f1_n(x) + O(1/d)); guess n = 0 (even), 1 (odd);
      the data choose n, and the scaling d = c / q^alpha is also fitted freely;
 (b') (z_k - gamma_k) z_k F'(z_k)^2 = eps C_k, C_k near 1 + <t^2>/gamma_k^2, one sign below 4 pi d;
 (c') the method ends at t = 4 pi d;
 (d') eps against d: e^{-4 pi d} d^beta, with the Slepian-type leading term
      delta_n(d) = (1/2) 2^(3n+2) sqrt(pi) (2 pi d)^(n+1/2) e^(-4 pi d) / n!  (n = 4, d = c gives the
      delta_4 of experiment 24 for zeta);
 (e') K = (z - gamma) gamma G^2 Lambda'^2 / eps against N2 C, N2 = (1/2 pi) int Lambda(1/2+it)^2 dt,
      G = exp(d g + f1_n).
Zeta (q = 1, through the same code) is the control: n = 4 and ln K about -1.05 at the first zero.

Input: results/exp26/runs (written by exp26_runs.py): the full runs (zeros of every state), the
"eps" runs (lowest eigenvalue and lowest vector at matrix sizes N = kappa d ln c, kappa = 4 ... 128,
and every whole d from 4 to 20 at kappa = 8 and 16) and the "odd" runs (the lowest state of the odd
block).

Part 9 is about the odd block. rStation paper 80 reports for real odd characters, "in the odd sector",
-ln mu_1 = 4 pi d - (9/2) ln d + C with C = -11.4 +- 0.3 (free fit: power 3.8). mu here is the lowest
eigenvalue of the odd block; part 9 fits its power of d, compares it with eps (ratio ~ d^2 if the
indices are n and n + 2) and reads the index of the odd state from its shape, t Lambda(t) exp(d g + f1_m).

What changed on 24 December 2026 against the first version of this script (17 December):
  - the lowest eigenvalue and the shape of the lowest state depend on the matrix size (kappa). The
    first version mixed runs of different kappa (11.8, 6.3, 4, 4 for d = 5, 8, 13, 20) in the fits of
    the index n and of the eigenvalue law. Now both are taken at equal kappa and corrected to the
    limit of a large matrix, with the correction measured on the cases that reach kappa = 64 to 128;
  - ring points that lie next to a zero are taken out of the curve (see shape());
  - the fits against d use every whole d from 4 to 20 and plain least squares with errors from the
    scatter (the constant of the eigenvalue law jumps by about 10% from one cut-off to the next);
  - J_k was an asymptotic series in 1/z^2 (wrong by 2% for a first zero as low as 5); it is now
    the exact finite sum  u_0^2 + 2 sum_n u_n^2 z^2 / (z^2 - t_n^2)  (u = unit lowest vector);
  - new checks: the matching of the zeros (index by index), the larger-matrix runs, the first
    correction of the constant K from the normalisation.

    PYTHONPATH=src ./.venv/bin/python experiments/exp26_analysis.py

Outputs: results/exp26/summary.json, run_analysis.log, fig1_characters.png, fig2_matrix_size.png,
fig3_odd_sector.png, ring_lambda.json (a cache of ln|Lambda| at the ring points). Memory: below
0.3 GB, one process.
The zero errors are numerical (high precision, stability-checked), not certified.
"""
from __future__ import annotations

import importlib.util
import json
import math
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from flint import arb
from scipy.interpolate import CubicSpline
from scipy.optimize import least_squares, minimize_scalar

from zv import RESULTS
from zv import ccm

_argv = sys.argv
sys.argv = _argv[:1]                       # exp26_runs reads the command line when it is imported
_spec = importlib.util.spec_from_file_location("exp26_runs", str(RESULTS.parent / "experiments" / "exp26_runs.py"))
R = importlib.util.module_from_spec(_spec)
sys.modules["exp26_runs"] = R
_spec.loader.exec_module(R)
sys.argv = _argv

OUT = RESULTS / "exp26"
NAMES = ["zeta", "chi3", "chi4", "chi7", "chi5", "chi8"]
DS = (5, 8, 13, 20)
PRED_N = {"zeta": 4, "chi3": 1, "chi4": 1, "chi7": 1, "chi5": 0, "chi8": 0}
KIND = {"zeta": "zeta", "chi3": "odd", "chi4": "odd", "chi7": "odd", "chi5": "even", "chi8": "even"}
KDOUBLE = (4, 8, 16, 32, 64, 128)
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
# zeta (the control) in black; the five characters take the first five slots of the validated
# palette (checked with the dataviz validator: no fail; markers and the legend carry the identity too)
COLORS = {"zeta": "#191919", "chi3": "#257de0", "chi4": "#f47230", "chi5": "#00b894", "chi7": "#f2a600",
          "chi8": "#ee7fac"}
MARK = {"zeta": "o", "chi3": "s", "chi4": "^", "chi7": "D", "chi5": "v", "chi8": "P"}
LABEL = {"zeta": "zeta (control)", "chi3": "chi mod 3 (odd)", "chi4": "chi mod 4 (odd)",
         "chi5": "chi mod 5 (even)", "chi7": "chi mod 7 (odd)", "chi8": "chi mod 8 (even)"}
mp.mp.dps = 60
XS = np.round(np.arange(0.1, 0.901, 0.1), 2)


def g_closed(x):
    x = np.asarray(x, dtype=float)
    return 2 * math.pi * (x * np.arcsin(x) + np.sqrt(1 - x * x) - 1)


def lcos(x):
    p = np.arcsin(np.asarray(x, dtype=float))
    return -np.log(np.cos(p / 2)), -np.log(np.cos(p))


def f1(x, nu, beta=0.5):
    """f1 with exponent nu = n + 1/2 on cos(p/2) and beta on cos p."""
    a, b = lcos(x)
    return nu * a + beta * b


def ln_delta_n(n, d):
    return (math.log(0.5 * 2 ** (3 * n + 2) * math.sqrt(math.pi) / math.factorial(n)) + (n + 0.5) * math.log(2 * math.pi * d)
            - 4 * math.pi * d)


def load(name, d, pfac=1.0, nfac=1.0):
    path = OUT / "runs" / (R.tag(name, d, pfac, nfac) + ".json")
    if not path.exists():
        return None
    return json.load(open(path))


def load_eps():
    out = {}
    for path in sorted((OUT / "runs").glob("eps_*.json")):
        e = json.load(open(path))
        out.setdefault((e["spec"], e["d"]), {})[e["kappa"]] = e
    return out


def load_odd():
    out = {}
    for path in sorted((OUT / "runs").glob("odd_*.json")):
        e = json.load(open(path))
        out.setdefault((e["spec"], e["d"]), {})[e["kappa"]] = e
    return out


# ------------------------------------------------------------------------------------------------
# Lambda on the line: at the ring points (cached), its norm N2 and second moment
# ------------------------------------------------------------------------------------------------
_RING = {}
_RING_PATH = OUT / "ring_lambda.json"
if _RING_PATH.exists():
    _RING = json.load(open(_RING_PATH))


def ring_lambda(name, d, L_text):
    """ln|Lambda(1/2 + i t_j)| and its sign at t_j = 2 pi j / L, for j = 0 .. while t_j <= 4 pi d."""
    key = "%s_d%d" % (name, d)
    if key in _RING and _RING[key]["L"] == L_text[:30]:
        return _RING[key]
    spec = R.get_spec(name)
    t, ln_abs, sign = [], [], []
    with ccm.working_precision(128):
        L = arb(L_text)
        j = 0
        while True:
            tj = 2 * arb.pi() * j / L if j else arb(0)
            if float(tj) > 4 * math.pi * d:
                break
            v = R.lam(spec, tj).real
            t.append(float(tj))
            ln_abs.append(float(abs(v).log()))
            sign.append(1 if v > 0 else -1)
            j += 1
    _RING[key] = {"L": L_text[:30], "t": t, "ln_abs": ln_abs, "sign": sign}
    return _RING[key]


def lambda_norms(name):
    """N2 = (1/2 pi) int Lambda(1/2 + it)^2 dt over the real line and the second moment
    int t^2 Lambda^2 / int Lambda^2 (Gauss-Legendre, 8 points on every interval of length 0.5 up to
    t = 80; Lambda^2 falls like exp(-pi t / 2))."""
    spec = R.get_spec(name)
    nodes, weights = np.polynomial.legendre.leggauss(8)
    s0 = s2 = 0.0
    with ccm.working_precision(128):
        for k in range(160):
            a, b = 0.5 * k, 0.5 * (k + 1)
            for u, w in zip(nodes, weights):
                t = 0.5 * (a + b) + 0.25 * u
                v = float(R.lam(spec, arb(t)).real) ** 2
                s0 += 0.25 * w * v
                s2 += 0.25 * w * v * t * t
    return s0 / math.pi, s2 / s0


def shape(e, name, d, tol=0.004):
    """ln|F(t_j)/F(0)| - ln|Lambda(t_j)/Lambda(0)| at the ring points with 0 < x <= 0.97, from the
    lowest vector ("u" of an eps run or "xi" of a full run): F(t_j) is proportional to (-1)^j u_j.

    Ring points next to a zero are taken out. The zeros of F are not exactly the zeros of Lambda, so
    at a ring point that lies very close to a zero the ratio F/Lambda is not a smooth number (it can
    even have the wrong sign, when the point lies between the zero of Lambda and the zero of F).
    Such a point shows as a spike in the smooth curve y_j = [ln ratio] - d g - f1_n (n predicted):
    r_j = y_j - (-y_{j-2} + 4 y_{j-1} + 4 y_{j+1} - y_{j+2})/6. A point with |r_j| > tol that is the
    largest of its five neighbours is taken out (and replaced by the interpolated value for the next
    pass; three passes)."""
    rg = ring_lambda(name, d, e["L"])
    vec = e["u"] if "u" in e else e["xi"]
    n = min(len(rg["t"]), len(vec))
    u = [mp.mpf(v) for v in vec[:n]]
    t = np.array(rg["t"][1:n])
    x = t / (4 * math.pi * d)
    lf = np.array([float(mp.log(abs(u[j] / u[0]))) for j in range(1, n)])
    ll = np.array(rg["ln_abs"][1:n]) - rg["ln_abs"][0]
    raw = lf - ll
    wrong_sign = np.array([((-1) ** j * u[j] / u[0] > 0) != (rg["sign"][j] * rg["sign"][0] > 0) for j in range(1, n)])
    xc = np.minimum(x, 0.9999)
    y = raw - d * g_closed(xc) - f1(xc, PRED_N[name] + 0.5)
    m = len(y)
    bad = np.zeros(m, dtype=bool)
    for _ in range(3):
        r = np.zeros(m)
        r[2:m - 2] = y[2:m - 2] - (-y[0:m - 4] + 4 * y[1:m - 3] + 4 * y[3:m - 1] - y[4:m]) / 6
        hit = [j for j in range(2, m - 2) if abs(r[j]) > tol and abs(r[j]) >= np.max(np.abs(r[j - 2:j + 3]))]
        if not hit:
            break
        for j in hit:
            bad[j] = True
            y[j] -= r[j]
    keep = (x <= 0.97) & ~bad
    return {"t": t[keep], "x": x[keep], "raw": raw[keep],
            "points_x_to_0.8": int(np.sum(x <= 0.8)), "taken_out_x_to_0.8": int(np.sum(bad & (x <= 0.8))),
            "taken_out_x": [float(v) for v in x[bad & (x <= 0.97)]],
            "wrong_sign_x": [float(v) for v in x[wrong_sign & (x <= 0.97)]],
            "wrong_sign_kept_x_to_0.8": int(np.sum(wrong_sign & keep & (x <= 0.8))),
            "signs_ok": not bool(np.any(wrong_sign & keep & (x <= 0.8)))}


def shape_odd(e, name, d, tol=0.004):
    """The same for the lowest state of the ODD block (vector "w", w[n-1] for the ring point t_n,
    n >= 1). Its transform is odd in t; the test is F_odd(t) = t Lambda(t) exp(d g(x) + f1_m(x)) up
    to a constant, with m = n + 2 predicted. Returned "raw" is
    ln|w_n/w_1| - ln(t_n/t_1) - ln|Lambda(t_n)/Lambda(t_1)| + d g(x_1): it must be
    d g(x) + f1_m(x) - f1_m(x_1). Ring points next to a zero are taken out as in shape()."""
    rg = ring_lambda(name, d, e["L"])
    w = [mp.mpf(v) for v in e["w"]]
    n = min(len(rg["t"]) - 1, len(w))
    t = np.array(rg["t"][1:n + 1])
    x = t / (4 * math.pi * d)
    lf = np.array([float(mp.log(abs(w[j] / w[0]))) for j in range(n)]) - np.log(t / t[0])
    ll = np.array(rg["ln_abs"][1:n + 1]) - rg["ln_abs"][1]
    raw = lf - ll + d * float(g_closed(x[0]))
    xc = np.minimum(x, 0.9999)
    y = raw - d * g_closed(xc) - f1(xc, PRED_N[name] + 2.5)
    m = len(y)
    bad = np.zeros(m, dtype=bool)
    for _ in range(3):
        r = np.zeros(m)
        r[2:m - 2] = y[2:m - 2] - (-y[0:m - 4] + 4 * y[1:m - 3] + 4 * y[3:m - 1] - y[4:m]) / 6
        hit = [j for j in range(2, m - 2) if abs(r[j]) > tol and abs(r[j]) >= np.max(np.abs(r[j - 2:j + 3]))]
        if not hit:
            break
        for j in hit:
            bad[j] = True
            y[j] -= r[j]
    keep = (x <= 0.97) & ~bad
    return {"t": t[keep], "x": x[keep], "raw": raw[keep], "x1": float(x[0])}


def index_fit_odd(x, raw, d, x1, lo=0.1, hi=0.8):
    """Index m of the odd state: least squares of raw - d g(x) = nu (a(x) - a(x1)) + (1/2)(b(x) - b(x1)),
    m = nu - 1/2, for lo <= x <= hi; and its rms."""
    sel = (x >= lo) & (x <= hi)
    a, b = lcos(x[sel])
    a1, b1 = lcos(np.array([x1]))
    A, Bv = a - a1[0], b - b1[0]
    Rr = raw[sel] - d * g_closed(x[sel])
    nu = float(np.sum((Rr - 0.5 * Bv) * A) / np.sum(A * A))
    rms = float(np.sqrt(np.mean((Rr - nu * A - 0.5 * Bv) ** 2)))
    return nu - 0.5, rms


def index_fit(x, Rr, lo=0.1, hi=0.8):
    """Least squares of R(x) = nu a(x) + (1/2) b(x) for lo <= x <= hi: n = nu - 1/2, rms; and the
    coefficient c2 of x^2 from the points with x <= 0.3 (f1_n has c2 = (2n + 5)/16)."""
    sel = (x >= lo) & (x <= hi)
    a, b = lcos(x[sel])
    nu = float(np.sum((Rr[sel] - 0.5 * b) * a) / np.sum(a * a))
    rms = float(np.sqrt(np.mean((Rr[sel] - nu * a - 0.5 * b) ** 2)))
    s3 = x <= 0.3
    c2 = float(np.sum(Rr[s3] * x[s3] ** 2) / np.sum(x[s3] ** 4))
    return nu - 0.5, rms, c2


def linfit(M, y):
    """Plain least squares y = M c. Returns c, the standard errors of c from the scatter of the
    residuals (sqrt of diag((M^T M)^-1) x RSS / (points - parameters)), and the residuals."""
    c, *_ = np.linalg.lstsq(M, y, rcond=None)
    r = y - M @ c
    dof = max(1, len(y) - M.shape[1])
    se = np.sqrt(np.diag(np.linalg.inv(M.T @ M)) * float(r @ r) / dof)
    return c, se, r


def on_grid(x, y, grid):
    """y(x) on a grid: cubic spline of y / x^2 (a slowly varying function) through the ring points."""
    cs = CubicSpline(x, y / x ** 2)
    return cs(grid) * grid ** 2


def steps_stat(Q):
    """Q[(name, d)][kappa] -> for kappa = 4 .. 64: the steps Q(kappa) - Q(2 kappa) of all cases."""
    out = {}
    for k in KDOUBLE[:-1]:
        vals = [(key, Q[key][k] - Q[key][2 * k]) for key in sorted(Q) if k in Q[key] and 2 * k in Q[key]]
        if vals:
            v = np.array([s for _, s in vals])
            out[k] = {"n": len(v), "mean": float(v.mean()), "sd": float(v.std(ddof=1)) if len(v) > 1 else float(abs(v[0]) / 2),
                      "min": float(v.min()), "max": float(v.max()), "cases": ["%s_d%d" % key for key, _ in vals]}
    return out


def cumulative(st):
    """Correction to the limit of a large matrix: C(kappa) = sum of the mean steps from kappa on,
    plus a tail after the last measured step (a third of it: the last two steps fall by about 4 per
    doubling). Error: the standard deviations of the steps in quadrature, and the whole tail."""
    ks = sorted(st)
    last = ks[-1]
    tail = abs(st[last]["mean"]) / 3
    C, E = {2 * last: math.copysign(tail, st[last]["mean"])}, {2 * last: tail}
    for k in reversed(ks):
        C[k] = C[2 * k] + st[k]["mean"]
        E[k] = math.sqrt(E[2 * k] ** 2 + st[k]["sd"] ** 2)
    return C, E


def main():
    lines = []

    def say(s=""):
        print(s, flush=True)
        lines.append(s)

    res = {"note": "zero errors are numerical (midpoint ground-state vector, high precision, stability-checked "
                   "by repeating cases at twice the precision), not certified",
           "definitions": {"d": "c / q", "x": "t / (4 pi d)", "kappa": "N / (d ln c), N the matrix size (modes -N..N)",
                           "K": "(z - gamma) gamma G^2 Lambda'(gamma)^2 / eps",
                           "G": "exp(d g(x) + f1_n(x))", "N2": "(1/2 pi) int Lambda(1/2+it)^2 dt",
                           "delta_n": "(1/2) 2^(3n+2) sqrt(pi) (2 pi d)^(n+1/2) e^(-4 pi d) / n!",
                           "n_fit": "least squares of R(x) = (n + 1/2)(-ln cos(p/2)) + (1/2)(-ln cos p), 0.1 <= x <= 0.8",
                           "R": "ln|F(t_j)/F(0)| - ln|Lambda(t_j)/Lambda(0)| - d g(x) at the ring points"}}
    runs = {}
    for name in NAMES:
        for d in DS:
            e = load(name, d)
            if e is None:
                say("missing run %s d=%d" % (name, d))
                continue
            runs[(name, d)] = e
    names = [n for n in NAMES if any((n, d) in runs for d in DS)]
    eps_runs = load_eps()
    pred_n = PRED_N

    # ---------------------------------------------------------------- 1. overview
    say("Experiment 26: analysis of %s" % __import__("time").strftime("%Y-%m-%d %H:%M"))
    say()
    say("1. The full runs (lowest state and all its zeros)")
    say("  name   q  a   d    c    N  kappa  bits   state   eps                  zeros<1.15x4pid  count ok  seconds")
    over = []
    for (name, d), e in sorted(runs.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
        cc = e.get("count_check", {})
        ok = (abs(cc.get("count_argument_principle", -1) - cc.get("found_sign_changes", -2)) < 0.01
              and abs(cc.get("count_tail", -1) - cc.get("found_tail", -2)) < 0.01 and cc.get("no_zero_in_0_to_0.25"))
        sec = e["seconds"]["total"] if isinstance(e["seconds"], dict) else e["seconds"]
        kap = e["N"] / (d * math.log(e["cutoff"]))
        over.append({"name": name, "q": e["conductor"], "parity": e["parity"], "d": d, "cutoff": e["cutoff"], "N": e["N"],
                     "kappa": kap, "prec_bits": e["prec_bits"], "ground_state": e["ground_state_parity"], "eps": e["eps"],
                     "eps_relative_radius": float(mp.mpf(e["eps_radius"].split("+/-")[0].strip("[ ")) / mp.mpf(e["eps"])),
                     "xi_certified": e.get("xi_certified"), "xi_radius_max": e.get("xi_radius_max"),
                     "n_zeros": len(e.get("zeros", [])), "count_check_ok": bool(ok), "seconds": sec,
                     "count_main": cc.get("count_argument_principle"), "count_tail": cc.get("count_tail"),
                     "peak_memory_gb": e.get("peak_memory_gb")})
        say("  %-5s %2d  %d  %2d  %4d  %3d  %5.1f  %4d   %-5s   %-20s %4d             %-5s  %7.0f" % (
            name, e["conductor"], e["parity"], d, e["cutoff"], e["N"], kap, e["prec_bits"], e["ground_state_parity"],
            mp.nstr(mp.mpf(e["eps"]), 8), len(e.get("zeros", [])), ok, sec))
    res["runs"] = over
    say("  all ground states even and certified: %s; all zero counts confirmed: %s" % (
        all(r["ground_state"] == "even" and r["xi_certified"] for r in over), all(r["count_check_ok"] for r in over)))

    # ---------------------------------------------------------------- 2. checks of the numerics
    say()
    say("2. Checks of the numerics")
    say("2a. The same case at twice the precision (digits = -log10 of the largest relative difference; the files keep 25 digits of every error)")
    checks = {}
    for name, d, pf, nf in R.EXTRA:
        a = load(name, d)
        b = load(name, d, pf, nf)
        if a is None or b is None or "zeros" not in a or "zeros" not in b:
            say("  %s d=%d precision x%.1f, N x%.1f: missing" % (name, d, pf, nf))
            continue
        ea, eb = [mp.mpf(r["signed_error"]) for r in a["zeros"]], [mp.mpf(r["signed_error"]) for r in b["zeros"]]
        xa = [float(mp.mpf(r["gamma"])) / (4 * math.pi * d) for r in a["zeros"]]
        n = min(len(ea), len(eb))
        rel = [float(abs(ea[i] - eb[i]) / abs(eb[i])) for i in range(n)]
        epsrel = float(abs(mp.mpf(a["eps"]) - mp.mpf(b["eps"])) / mp.mpf(b["eps"]))
        Crel = [float(abs(mp.mpf(ra["C"]) - mp.mpf(rb["C"])) / abs(mp.mpf(rb["C"]))) for ra, rb in zip(a["zeros"], b["zeros"])]
        gdiff = max(float(abs(mp.mpf(ra["gamma"]) - mp.mpf(rb["gamma"]))) for ra, rb in zip(a["zeros"], b["zeros"]))
        key = "%s_d%d_prec_x%.1f_N_x%.1f" % (name, d, pf, nf)
        sel1 = [i for i in range(n) if xa[i] < 1]
        sel8 = [i for i in range(n) if xa[i] < 0.8]
        ck = {"bits": [a["prec_bits"], b["prec_bits"]], "N": [a["N"], b["N"]], "eps_rel_diff": epsrel,
              "eps_ratio_small_over_large": float(mp.mpf(a["eps"]) / mp.mpf(b["eps"])),
              "max_rel_diff_error_all_zeros": max(rel), "max_rel_diff_error_below_4pid": max(rel[i] for i in sel1),
              "max_rel_diff_error_x_below_0.8": max(rel[i] for i in sel8), "max_rel_diff_C_below_4pid": max(Crel[i] for i in sel1),
              "max_abs_diff_true_zeros": gdiff, "zeros_compared": n, "zeros_compared_below_4pid": len(sel1)}
        if nf == 1.0:
            dig = lambda v: ">= 25 (all stored digits equal)" if v == 0 else "%.1f" % (-math.log10(v))
            ck["equal_digits_error_all_zeros"] = dig(max(rel))
            say("  %-6s d=%2d, %d against %d bits (N = %d): eps equal to %s digits; the %d zero errors (all, also above 4 pi d) equal to %s digits;"
                " C equal to %s digits; largest difference of the stored true zeros (60 digits) %.1e" % (
                    name, d, a["prec_bits"], b["prec_bits"], a["N"], dig(epsrel), n, dig(max(rel)), dig(max(Crel)), gdiff))
        else:
            first = float((ea[0] / mp.mpf(a["eps"])) / (eb[0] / mp.mpf(b["eps"])))
            ck["error_over_eps_ratio_first_zero"] = first
            pts = {}
            for v in (0.2, 0.4, 0.6, 0.8):
                i = min(sel1, key=lambda i: abs(xa[i] - v))
                pts[str(v)] = float((ea[i] / mp.mpf(a["eps"])) / (eb[i] / mp.mpf(b["eps"])))
            ck["error_over_eps_ratio_at_x"] = pts
            ck["C_first"] = [float(a["zeros"][0]["C"]), float(b["zeros"][0]["C"])]
            ck["t2_moment"] = [float(a["moments_t2_t4_t6"][0]), float(b["moments_t2_t4_t6"][0])]
            ck["F0_unit"] = [float(a["F0_unit"]), float(b["F0_unit"])]
            say("  %-6s d=%2d, N = %d against %d (matrix %.1f times larger, same precision): eps(small)/eps(large) = %.4f;"
                " (error/eps) small/large: %.5f at the first zero, %s at x = 0.2, 0.4, 0.6, 0.8;  C_1: %.5f against %.5f" % (
                    name, d, a["N"], b["N"], nf, ck["eps_ratio_small_over_large"], first,
                    ", ".join("%.4f" % pts[k] for k in pts), ck["C_first"][0], ck["C_first"][1]))
        checks[key] = ck
    res["stability_checks"] = checks

    # ---------------------------------------------------------------- 3. Lambda: N2 and second moment
    say()
    say("3. N2 = (1/2 pi) int Lambda(1/2+it)^2 dt and the second moment of Lambda^2 (Lambda = completed L; Riemann's xi for zeta)")
    N2, M2 = {}, {}
    for name in names:
        N2[name], M2[name] = lambda_norms(name)
        say("  %-5s N2 = %.6f   <t^2> of Lambda^2 = %.4f" % (name, N2[name], M2[name]))
    res["N2"] = N2
    res["t2_moment_of_Lambda_squared"] = M2

    # ---------------------------------------------------------------- 4. dependence on the matrix size
    say()
    say("4. Dependence on the matrix size: eps and the lowest vector at N = kappa d ln c (eps runs)")
    eps_tab, shp, nfit, c2fit, lneps = {}, {}, {}, {}, {}
    n_pts = n_out = n_wrong = 0
    wrong_min = 9.0
    for (name, d), byk in sorted(eps_runs.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
        ks = sorted(byk)
        lneps[(name, d)] = {k: float(mp.log(mp.mpf(byk[k]["eps"]))) for k in ks}
        nfit[(name, d)], c2fit[(name, d)] = {}, {}
        rows = []
        for k in ks:
            s = shape(byk[k], name, d)
            Rr = s["raw"] - d * g_closed(s["x"])
            n_f, rms, c2 = index_fit(s["x"], Rr)
            shp[(name, d, k)] = {"x": s["x"], "t": s["t"], "raw": s["raw"], "R": Rr, "signs_ok": s["signs_ok"]}
            n_pts += s["points_x_to_0.8"]
            n_out += s["taken_out_x_to_0.8"]
            n_wrong += len(s["wrong_sign_x"])
            if s["wrong_sign_x"]:
                wrong_min = min(wrong_min, min(s["wrong_sign_x"]))
            nfit[(name, d)][k], c2fit[(name, d)][k] = n_f, c2
            rows.append({"kappa": k, "N": byk[k]["N"], "prec_bits": byk[k]["prec_bits"], "eps": byk[k]["eps"],
                         "relative_residual": byk[k]["relative_residual"],
                         "eps_over_eps_at_largest_kappa": float(mp.mpf(byk[k]["eps"]) / mp.mpf(byk[ks[-1]]["eps"])),
                         "n_fit": n_f, "rms_of_fit": rms, "c2": c2, "signs_ok": s["signs_ok"],
                         "ring_points_x_to_0.8": s["points_x_to_0.8"], "taken_out_x_to_0.8": s["taken_out_x_to_0.8"],
                         "taken_out_x": s["taken_out_x"], "wrong_sign_x": s["wrong_sign_x"],
                         "peak_memory_gb": byk[k].get("peak_memory_gb"), "seconds": byk[k].get("seconds")})
        eps_tab["%s_d%d" % (name, d)] = rows
    json.dump(_RING, open(_RING_PATH, "w"))
    res["eps_runs"] = eps_tab
    n_eps = sum(len(v) for v in eps_tab.values())
    worst_res = max(r["relative_residual"] for v in eps_tab.values() for r in v)
    say("  %d eps runs for %d cases (name, d); largest relative residual of an eigenvalue %.1e" % (n_eps, len(eps_tab), worst_res))
    res["ring_points"] = {"points_x_to_0.8_all_runs": n_pts, "taken_out_x_to_0.8": n_out, "wrong_sign_points_x_to_0.97": n_wrong,
                          "lowest_x_with_wrong_sign": wrong_min if n_wrong else None,
                          "signs_agree_at_all_kept_points_x_to_0.8": all(r["signs_ok"] for v in eps_tab.values() for r in v),
                          "why": "a ring point very close to a zero: the zero of F is not exactly the zero of Lambda, so F/Lambda is not smooth there"}
    say("  ring points next to a zero (spikes in the curve, see shape()): %d of %d points with x <= 0.8 taken out; F and Lambda have the same"
        " sign at all kept points with x <= 0.8: %s; points with the wrong sign for x <= 0.97: %d (lowest at x = %.3f)" % (
            n_out, n_pts, res["ring_points"]["signs_agree_at_all_kept_points_x_to_0.8"], n_wrong, wrong_min if n_wrong else float("nan")))
    # the same case in a full run and in an eps run must give the same eigenvalue
    same = []
    for (name, d), e in runs.items():
        for k, ee in eps_runs.get((name, d), {}).items():
            if ee["N"] == e["N"]:
                same.append(float(abs(mp.mpf(ee["eps"]) / mp.mpf(e["eps"]) - 1)))
    res["eps_full_run_against_eps_run_same_N"] = {"cases": len(same), "max_relative_difference": max(same) if same else None}
    say("  eps of a full run against the eps run of the same matrix size: %d cases, largest relative difference %.1e" % (len(same), max(same) if same else float("nan")))

    say("4a. How fast eps converges: eps(kappa)/eps(largest kappa) - 1 for the cases with the longest lists")
    conv = {}
    for key in (("zeta", 5), ("chi4", 5), ("chi5", 5), ("zeta", 8), ("chi4", 8), ("chi5", 8)):
        if key not in eps_runs:
            continue
        ks = sorted(eps_runs[key])
        ref = lneps[key][ks[-1]]
        conv["%s_d%d" % key] = {str(k): math.expm1(lneps[key][k] - ref) for k in ks}
        say("  %-5s d=%d: " % key + ", ".join("%d: %.4f" % (k, math.expm1(lneps[key][k] - ref)) for k in ks))
    res["eps_convergence_fine"] = conv

    say("4b. Steps of ln eps, of the fitted index n and of the x^2 coefficient c2 from kappa to 2 kappa (all cases that have both sizes)")
    st_eps, st_n, st_c2 = steps_stat(lneps), steps_stat(nfit), steps_stat(c2fit)
    for label, st in (("ln eps", st_eps), ("n_fit", st_n), ("c2", st_c2)):
        for k in sorted(st):
            say("  %-6s %3d -> %3d: mean %.4f, sd %.4f, min %.4f, max %.4f  (%d cases)" % (
                label, k, 2 * k, st[k]["mean"], st[k]["sd"], st[k]["min"], st[k]["max"], st[k]["n"]))
    # the same steps for small and for large d separately (is the correction the same for all d?)
    split = {}
    for label, Q in (("ln eps", lneps), ("n_fit", nfit)):
        for grp, cond in (("d <= 8", lambda d: d <= 8), ("d >= 10", lambda d: d >= 10)):
            st = steps_stat({key: v for key, v in Q.items() if cond(key[1])})
            split["%s, %s" % (label, grp)] = {str(k): {"mean": st[k]["mean"], "sd": st[k]["sd"], "n": st[k]["n"]} for k in st}
            say("  %-6s %-7s: " % (label, grp) + "; ".join("%d->%d: %.4f +- %.4f (%d)" % (k, 2 * k, st[k]["mean"], st[k]["sd"], st[k]["n"]) for k in sorted(st)))
    C_eps, E_eps = cumulative(st_eps)
    C_n, E_n = cumulative(st_n)
    C_c2, E_c2 = cumulative(st_c2)
    res["matrix_size_steps"] = {"ln_eps": {str(k): v for k, v in st_eps.items()}, "n_fit": {str(k): v for k, v in st_n.items()},
                                "c2": {str(k): v for k, v in st_c2.items()}, "by_d_group": split}
    res["matrix_size_correction"] = {
        "how": "value at the limit = value at kappa minus C(kappa); C = sum of the mean steps from kappa on plus a tail of a third of the last step",
        "eps_factor": {str(k): {"eps_kappa_over_eps_limit": math.exp(C_eps[k]), "relative_error": E_eps[k]} for k in sorted(C_eps)},
        "n_fit": {str(k): {"correction": C_n[k], "error": E_n[k]} for k in sorted(C_n)},
        "c2": {str(k): {"correction": C_c2[k], "error": E_c2[k]} for k in sorted(C_c2)}}
    say("4c. Correction to the limit of a large matrix (sum of the mean steps, plus a tail)")
    say("  kappa:                     " + "  ".join("%8d" % k for k in sorted(C_eps)))
    say("  eps(kappa)/eps(limit):     " + "  ".join("%8.4f" % math.exp(C_eps[k]) for k in sorted(C_eps)))
    say("     its relative error:     " + "  ".join("%8.4f" % E_eps[k] for k in sorted(C_eps)))
    say("  n_fit(kappa) - n_fit(lim): " + "  ".join("%8.3f" % C_n[k] for k in sorted(C_n)))
    say("     its error:              " + "  ".join("%8.3f" % E_n[k] for k in sorted(C_n)))
    say("  c2(kappa) - c2(limit):     " + "  ".join("%8.4f" % C_c2[k] for k in sorted(C_c2)))

    # values at the limit of a large matrix, per case
    lim = {}
    for key in lneps:
        kmax = max(k for k in lneps[key] if k in KDOUBLE)
        lim[key] = {"kappa_used": kmax, "N_used": eps_runs[key][kmax]["N"],
                    "ln_eps": lneps[key][kmax] - C_eps[kmax], "ln_eps_err": E_eps[kmax],
                    "n_fit": nfit[key][kmax] - C_n[kmax], "n_fit_err": E_n[kmax],
                    "c2": c2fit[key][kmax] - C_c2[kmax], "c2_err": E_c2[kmax],
                    "n_fit_at_kappa_used": nfit[key][kmax], "ln_eps_at_kappa_used": lneps[key][kmax]}
    # test of the correction: predict the limit from kappa = 16 for the cases that reach 64 or more
    test = []
    for key in lneps:
        kmax = max(k for k in lneps[key] if k in KDOUBLE)
        if kmax >= 64 and 16 in lneps[key]:
            test.append({"case": "%s_d%d" % key, "eps_from_16_over_eps_from_%d" % kmax: math.exp(lneps[key][16] - C_eps[16] - lim[key]["ln_eps"]),
                         "n_from_16_minus_n_from_largest": nfit[key][16] - C_n[16] - lim[key]["n_fit"]})
    res["matrix_size_correction_test_from_kappa_16"] = test
    if test:
        v1 = [list(t.values())[1] for t in test]
        v2 = [t["n_from_16_minus_n_from_largest"] for t in test]
        say("  test: limit predicted from kappa = 16 against the limit from kappa >= 64, %d cases: eps ratio %.4f .. %.4f; n difference %.3f .. %.3f" % (
            len(test), min(v1), max(v1), min(v2), max(v2)))

    # ---------------------------------------------------------------- 5. (a') the shape of the lowest state
    say()
    say("5. (a') the lowest state: ln|F(t_j)/F(0)| - ln|Lambda(t_j)/Lambda(0)| = d g(x) + R(x), x = t_j/(4 pi d), d = c/q")
    # 5a. leading term at d = 20, largest matrix
    say("5a. Leading term at d = 20 (largest matrix of each case): [ln ratio]/d against g(x)")
    lead = {}
    gridA = np.round(np.arange(0.1, 0.951, 0.05), 2)
    for name in names:
        if (name, 20) not in lneps:
            continue
        kmax = max(k for k in lneps[(name, 20)] if k in KDOUBLE)
        s = shp[(name, 20, kmax)]
        y = on_grid(s["x"], s["raw"], gridA) / 20
        gg = g_closed(gridA)
        sel = gridA <= 0.9
        lead[name] = {"kappa": kmax, "x": gridA.tolist(), "ln_ratio_over_d": y.tolist(), "g": gg.tolist(),
                      "max_abs_difference_x_to_0.9": float(np.max(np.abs(y - gg)[sel])),
                      "max_relative_difference_x_to_0.9": float(np.max((np.abs(y - gg) / gg)[sel]))}
        say("  %-5s kappa %2d: " % (name, kmax) + ", ".join("x=%.1f: %.4f (g %.4f)" % (v, on_grid(s["x"], s["raw"], np.array([v]))[0] / 20, g_closed(v))
                                                         for v in (0.3, 0.6, 0.9)) + ";  largest relative difference for x <= 0.9: %.2f%%" % (
            100 * lead[name]["max_relative_difference_x_to_0.9"]))
    res["a_leading_term_d20"] = lead

    # 5b. slope in d at fixed x and fixed kappa: the coefficient of d must be g(x)
    say("5b. Fit at fixed x of [ln ratio](x; d) = d G(x) + H(x) + H2(x)/d over the cut-offs (kappa = 8 for every d): G against g")
    slope = {}
    grid = np.round(np.arange(0.1, 0.901, 0.1), 2)
    for name in names:
        ds = sorted(d for (nm, d) in lneps if nm == name and 8 in lneps[(nm, d)] and d >= 5)
        if len(ds) < 3:
            continue
        Y = np.array([on_grid(shp[(name, d, 8)]["x"], shp[(name, d, 8)]["raw"], grid) for d in ds])
        da = np.array(ds, dtype=float)
        cols = [da, np.ones_like(da)] + ([1 / da] if len(ds) >= 5 else [])
        M = np.vstack(cols).T
        coef, *_ = np.linalg.lstsq(M, Y, rcond=None)
        G, H = coef[0], coef[1]
        gg = g_closed(grid)
        # scale: G(x) = lam g(x / lam) if the true parameter is D = lam d
        s8 = grid <= 0.8
        obj = lambda lam: float(np.sum((G[s8] - lam * g_closed(np.minimum(grid[s8] / lam, 0.999999))) ** 2))
        lam = minimize_scalar(obj, bounds=(0.9, 1.1), method="bounded", options={"xatol": 1e-10}).x
        q = runs[(name, 5)]["conductor"] if (name, 5) in runs else 1
        alpha = 1 - math.log(lam) / math.log(q) if q > 1 else None
        n_H, rms_H, _ = index_fit(grid, H, lo=0.1, hi=0.8)
        slope[name] = {"d_used": ds, "terms": len(cols), "x": grid.tolist(), "G": G.tolist(), "g": gg.tolist(), "H": H.tolist(),
                       "max_abs_G_minus_g": float(np.max(np.abs(G - gg)[s8])), "max_rel_G_minus_g": float(np.max((np.abs(G - gg) / gg)[s8])),
                       "note": "largest differences and D/d from x <= 0.8; at x = 0.9 the small cut-offs are too close to the end of the method",
                       "D_over_d": float(lam), "alpha": alpha, "n_fit_of_H_at_kappa_8": n_H}
        say("  %-5s d = %s: " % (name, ",".join(str(d) for d in ds)) + "  ".join("%.5f" % v for v in G))
        say("        g(x) at x = 0.1 .. 0.9:" + " " * max(0, len(",".join(str(d) for d in ds)) - 14) + "  ".join("%.5f" % v for v in gg)
            + "   for x <= 0.8: largest |G - g| = %.5f (%.2f%%);  D/d = %.5f%s" % (slope[name]["max_abs_G_minus_g"], 100 * slope[name]["max_rel_G_minus_g"], lam,
                                                                  ", alpha = %.5f" % alpha if alpha is not None else ""))
    res["a_slope_in_d"] = slope

    # 5c. the next term: fitted index per case
    say("5c. Next term: fitted index n (R = (n + 1/2)(-ln cos(p/2)) + (1/2)(-ln cos p), 0.1 <= x <= 0.8) and x^2 coefficient c2;"
        " predicted n: 4 (zeta), 1 (odd), 0 (even); f1_n has c2 = (2n+5)/16")
    say("  name    d  kappa: n_fit at each matrix size ...                       -> limit of a large matrix    minus predicted   c2 limit (f1_n: c2)")
    nt = []
    for name in names:
        for d in sorted(d for (nm, d) in lneps if nm == name):
            key = (name, d)
            ks = [k for k in sorted(nfit[key]) if k in KDOUBLE]
            L_ = lim[key]
            nt.append({"name": name, "d": d, "n_fit_by_kappa": {str(k): nfit[key][k] for k in sorted(nfit[key])},
                       "c2_by_kappa": {str(k): c2fit[key][k] for k in sorted(c2fit[key])},
                       "kappa_used": L_["kappa_used"], "n_limit": L_["n_fit"], "n_limit_err": L_["n_fit_err"],
                       "n_limit_minus_predicted": L_["n_fit"] - pred_n[name], "c2_limit": L_["c2"], "c2_limit_err": L_["c2_err"],
                       "c2_predicted": (2 * pred_n[name] + 5) / 16.0,
                       "rms_of_fit_at_kappa_used": [r["rms_of_fit"] for r in eps_tab["%s_d%d" % key] if r["kappa"] == L_["kappa_used"]][0]})
            say("  %-5s  %2d  " % (name, d) + " ".join("%d: %.3f" % (k, nfit[key][k]) for k in ks).ljust(58)
                + " -> %.2f +- %.2f     %+.2f            %.3f (%.4f)" % (L_["n_fit"], L_["n_fit_err"], L_["n_fit"] - pred_n[name], L_["c2"], (2 * pred_n[name] + 5) / 16.0))
    res["a_next_term"] = nt
    # differences between the families at equal d and equal kappa
    say("5d. Differences of the fitted index between the families, at equal d and equal kappa (predicted: odd - even = 1, zeta - odd = 3, zeta - even = 4)")
    fam = []
    for d in DS:
        for k in (4, 8, 16):
            vals = {}
            for name in names:
                if (name, d) in nfit and k in nfit[(name, d)]:
                    vals.setdefault(KIND[name], []).append(nfit[(name, d)][k])
            if all(t in vals for t in ("zeta", "odd", "even")) and len(vals["odd"]) == 3 and len(vals["even"]) == 2:
                row = {"d": d, "kappa": k, "odd": vals["odd"], "even": vals["even"], "zeta": vals["zeta"][0],
                       "odd_minus_even": float(np.mean(vals["odd"]) - np.mean(vals["even"])),
                       "zeta_minus_odd": float(vals["zeta"][0] - np.mean(vals["odd"])),
                       "zeta_minus_even": float(vals["zeta"][0] - np.mean(vals["even"]))}
                fam.append(row)
                say("  d=%2d kappa=%2d: odd %s, even %s, zeta %.2f;  odd - even = %.2f, zeta - odd = %.2f, zeta - even = %.2f" % (
                    d, k, "/".join("%.2f" % v for v in vals["odd"]), "/".join("%.2f" % v for v in vals["even"]), vals["zeta"][0],
                    row["odd_minus_even"], row["zeta_minus_odd"], row["zeta_minus_even"]))
    res["a_family_differences"] = fam
    # the same differences without chi3 at d = 20 (an outlier) are easy to read from the table; summary over d >= 8
    sel = [r for r in fam if r["d"] >= 8]
    if sel:
        res["a_family_differences_summary_d_ge_8"] = {
            "odd_minus_even": [float(np.mean([r["odd_minus_even"] for r in sel])), float(np.std([r["odd_minus_even"] for r in sel]))],
            "zeta_minus_odd": [float(np.mean([r["zeta_minus_odd"] for r in sel])), float(np.std([r["zeta_minus_odd"] for r in sel]))],
            "zeta_minus_even": [float(np.mean([r["zeta_minus_even"] for r in sel])), float(np.std([r["zeta_minus_even"] for r in sel]))]}
        s_ = res["a_family_differences_summary_d_ge_8"]
        say("  mean and spread over the rows with d >= 8: odd - even = %.2f +- %.2f, zeta - odd = %.2f +- %.2f, zeta - even = %.2f +- %.2f" % (
            *s_["odd_minus_even"], *s_["zeta_minus_odd"], *s_["zeta_minus_even"]))
    # free scaling per run (two parameters D and nu; they are strongly tied, shown for the record)
    say("5e. Two free parameters per case (largest matrix): ln ratio = D g(t/4 pi D) + f1_nu(t/4 pi D), t <= 0.8 x 4 pi c/q")
    scal = {}
    for name in names:
        for d in sorted(d for (nm, d) in lneps if nm == name and d in DS):
            kmax = lim[(name, d)]["kappa_used"]
            s = shp[(name, d, kmax)]
            sel_ = s["x"] <= 0.8
            t, y = s["t"][sel_], s["raw"][sel_]

            def resid(p):
                D, nu = p
                x = np.minimum(t / (4 * math.pi * D), 0.999999)
                return D * g_closed(x) + f1(x, nu) - y
            sol = least_squares(resid, [float(d), 1.0], bounds=([0.2 * d, -20], [5 * d, 40]))
            D, nu = sol.x
            q = runs[(name, d)]["conductor"] if (name, d) in runs else 1
            c = q * d
            alpha = math.log(c / D) / math.log(q) if q > 1 else None
            scal["%s_d%d" % (name, d)] = {"kappa": kmax, "D": float(D), "D_over_c_over_q": float(D / d), "n": float(nu - 0.5),
                                          "alpha": alpha, "rms": float(np.sqrt(np.mean(sol.fun ** 2)))}
            say("  %-5s d=%2d kappa=%2d: D/(c/q) = %.5f, n = %.2f, alpha = %s, rms %.4f" % (
                name, d, kmax, D / d, nu - 0.5, "%.5f" % alpha if alpha is not None else "-", np.sqrt(np.mean(sol.fun ** 2))))
    res["a_free_scaling_per_run"] = scal
    # 5f. the fitted index against d (all cut-offs that were run), in the limit of a large matrix
    say("5f. Fitted index n against d, corrected to the limit of a large matrix (from the largest kappa of each case; error of the"
        " correction: 0.07 from kappa 8, 0.02 from 16, 0.01 or less from 32 on); then n(d) = n_inf + s/d by least squares (errors from the scatter)")
    nscan = {}
    for name in names:
        ds = sorted(d for (nm, d) in lim if nm == name)
        da = np.array(ds, dtype=float)
        nl = np.array([lim[(name, d)]["n_fit"] for d in ds])
        out = {"d": ds, "kappa_used": [lim[(name, d)]["kappa_used"] for d in ds], "n_limit": nl.tolist(),
               "n_at_kappa_8": [nfit[(name, d)].get(8) for d in ds], "predicted": pred_n[name], "fits": {}}
        say("  %-5s predicted %d;  d: n  " % (name, pred_n[name]) + "  ".join("%d: %.2f" % (d, v) for d, v in zip(ds, nl)))
        for lab, dmin in (("d>=5", 5), ("d>=8", 8), ("d>=10", 10)):
            s_ = da >= dmin
            if s_.sum() < 4:
                continue
            c_, se_, r_ = linfit(np.vstack([np.ones(s_.sum()), 1 / da[s_]]).T, nl[s_])
            out["fits"][lab] = {"n_points": int(s_.sum()), "n_inf": float(c_[0]), "n_inf_se": float(se_[0]), "s": float(c_[1]), "s_se": float(se_[1]),
                                "rms_residual": float(np.sqrt(np.mean(r_ ** 2))), "mean": float(nl[s_].mean()), "sd": float(nl[s_].std(ddof=1)),
                                "min": float(nl[s_].min()), "max": float(nl[s_].max())}
            f_ = out["fits"][lab]
            say("        %-5s (%2d cut-offs): mean %.2f, sd %.2f, from %.2f to %.2f;  n_inf = %.2f +- %.2f, s = %.1f +- %.1f, rms %.2f;  n_inf - predicted = %+.2f" % (
                lab, f_["n_points"], f_["mean"], f_["sd"], f_["min"], f_["max"], f_["n_inf"], f_["n_inf_se"], f_["s"], f_["s_se"], f_["rms_residual"],
                f_["n_inf"] - pred_n[name]))
        nscan[name] = out
    res["a_index_against_d"] = nscan
    # differences between the families from the limit values, at every d that all six functions have
    common = sorted(set.intersection(*[set(nscan[n]["d"]) for n in names])) if len(names) == 6 else []
    if common:
        val = lambda n, d: nscan[n]["n_limit"][nscan[n]["d"].index(d)]
        rows = []
        for d in common:
            odd = np.mean([val(n, d) for n in names if KIND[n] == "odd"])
            even = np.mean([val(n, d) for n in names if KIND[n] == "even"])
            rows.append({"d": d, "odd_minus_even": float(odd - even), "zeta_minus_odd": float(val("zeta", d) - odd), "zeta_minus_even": float(val("zeta", d) - even)})
        res["a_family_differences_limit"] = rows
        for lab, dmin in (("d>=5", 5), ("d>=10", 10)):
            rr = [r for r in rows if r["d"] >= dmin]
            if len(rr) >= 2:
                stat = {k: [float(np.mean([r[k] for r in rr])), float(np.std([r[k] for r in rr], ddof=1))] for k in ("odd_minus_even", "zeta_minus_odd", "zeta_minus_even")}
                res["a_family_differences_limit_" + lab] = {"n_cutoffs": len(rr), **stat}
                say("  family differences of the limit values, %s (%d cut-offs; mean and sd over d): odd - even = %.2f +- %.2f (predicted 1),"
                    " zeta - odd = %.2f +- %.2f (3), zeta - even = %.2f +- %.2f (4)" % (lab, len(rr), *stat["odd_minus_even"], *stat["zeta_minus_odd"], *stat["zeta_minus_even"]))

    # 5g. which whole index fits the shape: rms of R - f1_n for n = 0 .. 6 (R corrected to a large matrix)
    say("5g. Whole indices on the shape of the lowest state: rms of [R(x) - correction for the matrix size] - f1_n(x) over 0.1 <= x <= 0.8, n = 0 .. 6")
    whole = {}
    for name in names:
        rows = []
        for d in sorted(d for (nm, d) in lim if nm == name and d >= 8):
            k = lim[(name, d)]["kappa_used"]
            sh = shp[(name, d, k)]
            sel_ = (sh["x"] >= 0.1) & (sh["x"] <= 0.8)
            a_, b_ = lcos(sh["x"][sel_])
            Rc = sh["R"][sel_] - C_n[k] * a_
            rms = [float(np.sqrt(np.mean((Rc - (n + 0.5) * a_ - 0.5 * b_) ** 2))) for n in range(7)]
            rows.append({"d": d, "kappa_used": k, "n_limit": lim[(name, d)]["n_fit"], "rms_n_0_to_6": rms, "best_whole_n": int(np.argmin(rms)),
                         "size_of_R_at_x_0.8": float(np.interp(0.8, sh["x"], sh["R"])), "d_g_at_x_0.8": float(d * g_closed(0.8))})
        best = [r["best_whole_n"] for r in rows]
        whole[name] = {"cases_d_ge_8": rows, "count_of_best_whole_n": {str(n): best.count(n) for n in sorted(set(best))}}
        r20 = [r for r in rows if r["d"] == 20]
        say("  %-5s (predicted %d): best whole n over the %d cut-offs d >= 8: %s;   at d = 20: rms for n = 0..6: %s" % (
            name, pred_n[name], len(rows), ", ".join("n = %s in %d" % (k_, v_) for k_, v_ in whole[name]["count_of_best_whole_n"].items()),
            " ".join("%.4f" % v for v in r20[0]["rms_n_0_to_6"]) if r20 else "-"))
    res["a_whole_index_test"] = whole

    # ---------------------------------------------------------------- 6. (b'), (e') the zero errors
    say()
    say("6. (b'), (e') zero errors (full runs). K = (z - gamma) gamma G^2 Lambda'^2 / eps, G = exp(d g + f1_n), n predicted (4, 1, 0)")
    zer = {}
    b_rows = []
    for (name, d), e in sorted(runs.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
        if "zeros" not in e:
            continue
        eps = mp.mpf(e["eps"])
        zz = e["zeros"]
        gam = np.array([float(mp.mpf(r["gamma"])) for r in zz])
        zf = np.array([float(mp.mpf(r["z"])) for r in zz])
        err = [mp.mpf(r["signed_error"]) for r in zz]
        lnerr = np.array([float(mp.log(abs(v))) for v in err])
        sign = np.array([1 if v > 0 else -1 for v in err])
        lnlp = np.array([float(mp.log(abs(mp.mpf(r["Lambda_prime"])))) for r in zz])
        C = np.array([float(mp.mpf(r["C"])) for r in zz])
        Jas = np.array([float(mp.mpf(r["J"])) for r in zz])
        S3 = np.array([float(mp.mpf(r["sum_part_to_3x"])) for r in zz])
        S2 = np.array([float(mp.mpf(r["sum_part_to_2x"])) for r in zz])
        # exact J_k = u_0^2 + 2 sum_n u_n^2 z^2 / (z^2 - t_n^2), u the unit lowest vector
        xi = [mp.mpf(v) for v in e["xi"]]
        ssq = xi[0] ** 2 + 2 * sum(v * v for v in xi[1:])
        u2 = np.array([float(v * v / ssq) for v in xi])
        Lf = float(mp.mpf(e["L"]))
        tn2 = (2 * math.pi * np.arange(len(xi)) / Lf) ** 2
        J = np.array([u2[0] + 2 * np.sum(u2[1:] * z * z / (z * z - tn2[1:])) for z in zf])
        x = gam / (4 * math.pi * d)
        ok = x < 1
        mid = ok & (x < 0.8)
        lneps_ = float(mp.log(eps))
        n_p = pred_n[name]
        xs = np.minimum(x, 0.999999)
        lnK_g = lnerr + np.log(gam) + 2 * lnlp - lneps_ + 2 * d * g_closed(xs)
        lnK_p = lnK_g + 2 * f1(xs, n_p + 0.5)
        mom = [float(mp.mpf(v)) for v in e["moments_t2_t4_t6"]]
        A2N2 = float(mp.mpf(e["F0_unit"]) ** 2 / mp.mpf(e["Lambda_half"]) ** 2) * N2[name]
        gaps = np.diff(gam)
        big = np.where(np.exp(lnerr[:-1]) > 0.5 * gaps)[0]
        flip = np.where(sign != sign[0])[0]
        mism = [i for i, r in enumerate(zz) if r["z_index"] != r["k"] - 1]
        ratio_id = C / (J + S3)
        Kp = math.exp(lnK_p[0])
        row = {"name": name, "d": d, "kappa": e["N"] / (d * math.log(e["cutoff"])), "zeros_below_4pid": int(ok.sum()),
               "zeros_x_below_0.8": int(mid.sum()),
               "all_same_sign_below_4pid": bool((sign[ok] == sign[0]).all()), "sign": int(sign[0]),
               "zeros_before_first_sign_flip": int(flip[0]) if len(flip) else len(sign),
               "first_sign_flip_x": float(x[flip[0]]) if len(flip) else None,
               "first_error_above_half_gap_x": float(x[big[0]]) if len(big) else None,
               "first_index_mismatch_x": float(x[mism[0]]) if mism else None,
               "log10_error_first": float(lnerr[0] / math.log(10)),
               "log10_error_range_x_below_0.8": [float(lnerr[mid].min() / math.log(10)), float(lnerr[mid].max() / math.log(10))],
               "gamma_first": float(gam[0]), "t2_moment": mom[0], "C_first": float(C[0]), "J_exact_first": float(J[0]),
               "J_asymptotic_series_first": float(Jas[0]),
               "one_plus_t2_over_gamma2_first": 1 + mom[0] / gam[0] ** 2,
               "C_first_over_one_plus_t2_over_gamma2": float(C[0] / (1 + mom[0] / gam[0] ** 2)),
               "C_over_Jexact_plus_sum3_first": float(ratio_id[0]),
               "C_over_Jasymptotic_plus_sum3_first": float(C[0] / (Jas[0] + S3[0])),
               "C_over_Jexact_plus_sum3_range_x_below_0.8": [float(ratio_id[mid].min()), float(ratio_id[mid].max())],
               "sum3_minus_sum2_max_rel_x_below_0.8": float(np.max(np.abs(S3 - S2)[mid] / C[mid])),
               "C_range_x_below_0.8": [float(C[mid].min()), float(C[mid].max())],
               "C_at_x": {str(v): float(np.interp(v, x[ok], C[ok])) for v in (0.2, 0.4, 0.6, 0.8)},
               "lnK_g_only_first": float(lnK_g[0]), "K_g_only_first": float(math.exp(lnK_g[0])),
               "lnK_pred_n_first": float(lnK_p[0]), "K_pred_n_first": Kp, "pred_n": n_p,
               "N2": N2[name], "N2_times_C_first": N2[name] * float(C[0]),
               "K_pred_over_N2_C_first": float(Kp / (N2[name] * C[0])),
               "K_pred_over_N2_C_times_norm_first": float(Kp / (N2[name] * C[0] * (1 + mom[0] / (8 * math.pi * d)))),
               "A2_N2": A2N2,
               "lnK_over_C_drift_at_x": {str(v): float(np.interp(v, x[ok], (lnK_p - np.log(np.abs(C)))[ok]) - (lnK_p[0] - math.log(C[0])))
                                         for v in (0.2, 0.4, 0.6, 0.8)}}
        b_rows.append(row)
        zer[(name, d)] = {"x": x, "gam": gam, "lnerr": lnerr, "sign": sign, "C": C, "J": J, "S3": S3, "lnK_p": lnK_p, "lnK_g": lnK_g}
        say("  %-5s d=%2d: %3d zeros < 4 pi d; sign %+d for the first %d zeros (first flip at x = %s); log10|err| %.1f (first) .. %.1f (x<0.8);"
            " ln K first: g only %.4f, with f1_%d %.4f; K/(N2 C_1) = %.4f; with the norm factor %.4f; A^2 N2 = %.4f" % (
                name, d, row["zeros_below_4pid"], row["sign"], row["zeros_before_first_sign_flip"],
                "%.3f" % row["first_sign_flip_x"] if row["first_sign_flip_x"] else "none",
                row["log10_error_first"], row["log10_error_range_x_below_0.8"][1], row["lnK_g_only_first"], n_p, row["lnK_pred_n_first"],
                row["K_pred_over_N2_C_first"], row["K_pred_over_N2_C_times_norm_first"], A2N2))
        say("          gamma_1 = %.4f, C_1 = %.5f, 1 + <t^2>/gamma_1^2 = %.5f (<t^2> = %.4f), exact J_1 = %.5f (series %.5f);"
            " C/(J + sum part) = %.5f at k=1 (with the series %.5f), %.4f .. %.4f for x<0.8; C at x = 0.2/0.4/0.6/0.8: %s" % (
                gam[0], row["C_first"], row["one_plus_t2_over_gamma2_first"], mom[0], row["J_exact_first"], row["J_asymptotic_series_first"],
                row["C_over_Jexact_plus_sum3_first"], row["C_over_Jasymptotic_plus_sum3_first"], *row["C_over_Jexact_plus_sum3_range_x_below_0.8"],
                "/".join("%.3f" % v for v in row["C_at_x"].values())))
    res["b_zero_errors"] = b_rows
    # K/(N2 C_1) against d: limit and 1/d coefficient
    say("  K/(N2 C_1) at the first zero = r + b/d (least squares over the d of each function); predicted b from the norm: <t^2>/(8 pi)")
    klim = {}
    for name in names:
        rr = [r for r in b_rows if r["name"] == name]
        if len(rr) < 3:
            continue
        da = np.array([r["d"] for r in rr], dtype=float)
        y = np.array([r["K_pred_over_N2_C_first"] for r in rr])
        b_, r_ = np.polyfit(1 / da, y, 1)
        klim[name] = {"limit": float(r_), "b": float(b_), "b_predicted_from_norm": M2[name] / (8 * math.pi),
                      "values": {str(int(d)): float(v) for d, v in zip(da, y)},
                      "with_norm_factor": {str(r["d"]): r["K_pred_over_N2_C_times_norm_first"] for r in rr}}
        say("    %-5s %s -> limit %.4f, b = %.3f (norm: %.3f); with the norm factor: %s" % (
            name, ", ".join("%.4f" % v for v in y), r_, b_, M2[name] / (8 * math.pi),
            ", ".join("%.4f" % r["K_pred_over_N2_C_times_norm_first"] for r in rr)))
    res["e_K_against_N2"] = klim
    say("  ln(K/C) - ln(K/C at the first zero) at x = 0.2, 0.4, 0.6, 0.8 (n predicted; full runs, kappa = 4 at d = 13 and 20):")
    for r in b_rows:
        if r["d"] in (13, 20):
            say("    %-5s d=%2d: %s" % (r["name"], r["d"], ", ".join("%.3f" % v for v in r["lnK_over_C_drift_at_x"].values())))

    # ---------------------------------------------------------------- 7. (c') end of the method
    say()
    say("7. (c') where the method ends, in units of 4 pi d: the error first passes half the gap to the next zero; first sign flip;"
        " first zero whose nearest zero of F has another index")
    for r in b_rows:
        say("  %-5s d=%2d: half gap at x = %s; first sign flip at x = %s; first index mismatch at x = %s" % (
            r["name"], r["d"], "%.3f" % r["first_error_above_half_gap_x"] if r["first_error_above_half_gap_x"] else "none",
            "%.3f" % r["first_sign_flip_x"] if r["first_sign_flip_x"] else "none",
            "%.3f" % r["first_index_mismatch_x"] if r["first_index_mismatch_x"] else "none"))
    cend = {}
    for label, key in (("half_gap", "first_error_above_half_gap_x"), ("sign_flip", "first_sign_flip_x"), ("index_mismatch", "first_index_mismatch_x")):
        for grp in ("zeta", "characters"):
            v = [r[key] for r in b_rows if r[key] is not None and ((r["name"] == "zeta") == (grp == "zeta"))]
            cend["%s_%s" % (label, grp)] = {"n": len(v), "min": min(v), "max": max(v), "mean": float(np.mean(v)), "none": sum(
                1 for r in b_rows if r[key] is None and ((r["name"] == "zeta") == (grp == "zeta")))}
            say("  %-14s %-10s: %d runs, x from %.3f to %.3f, mean %.3f (not reached below 1.15: %d)" % (
                label, grp, len(v), min(v), max(v), np.mean(v), cend["%s_%s" % (label, grp)]["none"]))
    res["c_end_of_method"] = cend

    # ---------------------------------------------------------------- 8. (d') the lowest eigenvalue
    say()
    say("8. (d') lowest eigenvalue in the limit of a large matrix: ln eps = -4 pi d + beta ln d + const (plain least squares, errors from the"
        " scatter); rho_n = eps / delta_n(d), n predicted")
    dfit = {}
    for name in names:
        ds = sorted(d for (nm, d) in lim if nm == name)
        if len(ds) < 3:
            continue
        da = np.array(ds, dtype=float)
        le = np.array([lim[(name, d)]["ln_eps"] for d in ds])
        er = np.array([lim[(name, d)]["ln_eps_err"] for d in ds])
        y = le + 4 * math.pi * da
        n_p = pred_n[name]
        out = {"d": ds, "kappa_used": [lim[(name, d)]["kappa_used"] for d in ds], "ln_eps_limit": le.tolist(), "ln_eps_error": er.tolist(),
               "eps_limit": [mp.nstr(mp.e ** mp.mpf(float(v)), 6) for v in le],
               "eps_times_exp_4pid": np.exp(y).tolist(), "pred_n": n_p,
               "rho_pred_n": {str(d): float(math.exp(lim[(name, d)]["ln_eps"] - ln_delta_n(n_p, d))) for d in ds}}
        fits_ = {}
        for lab, dmin in (("d>=5", 5), ("d>=8", 8), ("d>=10", 10)):
            s_ = da >= dmin
            if s_.sum() < 4:
                continue
            coef, se, resid = linfit(np.vstack([np.log(da[s_]), np.ones(s_.sum())]).T, y[s_])
            c3, se3, _ = linfit(np.vstack([-da[s_], np.log(da[s_]), np.ones(s_.sum())]).T, le[s_])
            lr = le[s_] - np.array([ln_delta_n(n_p, d) for d in da[s_]])
            fits_[lab] = {"n_points": int(s_.sum()), "beta": float(coef[0]), "beta_se": float(se[0]),
                          "const": float(math.exp(coef[1])), "ln_const_se": float(se[1]),
                          "rms_residual_ln": float(np.sqrt(np.mean(resid ** 2))), "max_abs_residual_ln": float(np.max(np.abs(resid))),
                          "beta_minus_predicted": float(coef[0] - n_p - 0.5),
                          "free_rate_over_4pi": float(c3[0] / (4 * math.pi)), "free_rate_over_4pi_se": float(se3[0] / (4 * math.pi)),
                          "free_beta": float(c3[1]), "free_beta_se": float(se3[1]),
                          "rho_pred_n_geometric_mean": float(math.exp(lr.mean())), "rho_pred_n_sd_ln": float(lr.std(ddof=1))}
        out["fits"] = fits_
        out["local_power"] = {"%d-%d" % (ds[i], ds[i + 1]): float((y[i + 1] - y[i]) / math.log(da[i + 1] / da[i])) for i in range(len(ds) - 1)}
        dfit[name] = out
        say("  %-5s d = %s (kappa used: %s)" % (name, ", ".join(str(d) for d in ds), ", ".join(str(k) for k in out["kappa_used"])))
        say("        eps e^{4 pi d} = %s" % ", ".join("%.4g" % v for v in np.exp(y)))
        say("        rho_%d = %s" % (n_p, ", ".join("%.3f" % v for v in out["rho_pred_n"].values())))
        say("        local power between neighbours: %s" % ", ".join("%.2f" % v for v in out["local_power"].values()))
        for lab, f in fits_.items():
            say("        fit %-5s (%2d cut-offs): beta = %.2f +- %.2f (predicted %.1f), const = %.4g, rms of ln eps %.3f;  rate free: rate/(4 pi) = %.4f +- %.4f"
                " with beta = %.2f +- %.2f;  power fixed at %.1f: rho_%d = %.2f (sd of ln rho %.2f)" % (
                    lab, f["n_points"], f["beta"], f["beta_se"], n_p + 0.5, f["const"], f["rms_residual_ln"], f["free_rate_over_4pi"],
                    f["free_rate_over_4pi_se"], f["free_beta"], f["free_beta_se"], n_p + 0.5, n_p, f["rho_pred_n_geometric_mean"], f["rho_pred_n_sd_ln"]))
    res["d_eps_fit"] = dfit
    # the old way (full runs, mixed kappa), for comparison
    old = {}
    for name in names:
        ds = [d for d in DS if (name, d) in runs]
        y = np.array([float(mp.log(mp.mpf(runs[(name, d)]["eps"]))) + 4 * math.pi * d for d in ds])
        beta, _ = np.polyfit(np.log(np.array(ds, dtype=float)), y, 1)
        old[name] = {"d": ds, "kappa": [runs[(name, d)]["N"] / (d * math.log(runs[(name, d)]["cutoff"])) for d in ds], "beta": float(beta)}
    res["d_eps_fit_full_runs_mixed_kappa"] = old
    say("  for comparison, the power from the full runs as they are (kappa from 4 to 20, not corrected): "
        + ", ".join("%s %.2f" % (n, old[n]["beta"]) for n in old))

    # ---------------------------------------------------------------- 9. the odd sector
    odd_runs = load_odd()
    odd = {}
    if odd_runs:
        say()
        say("9. The lowest state of the ODD block (the 'odd sector' of rStation paper 80); mu = its eigenvalue; predicted index n + 2 (6, 3, 2)")
        lnmu, mfit, oshp = {}, {}, {}
        for (name, d), byk in sorted(odd_runs.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
            lnmu[(name, d)] = {k: float(mp.log(mp.mpf(byk[k]["mu_odd"]))) for k in byk}
            mfit[(name, d)] = {}
            for k in byk:
                so = shape_odd(byk[k], name, d)
                oshp[(name, d, k)] = so
                mfit[(name, d)][k] = index_fit_odd(so["x"], so["raw"], d, so["x1"])[0]
        json.dump(_RING, open(_RING_PATH, "w"))
        n_odd = sum(len(v) for v in odd_runs.values())
        worst_o = max(e["relative_residual"] for v in odd_runs.values() for e in v.values())
        # the same eigenvalue from the both-block eps runs (lowest_odd), where both exist
        cmp_ = []
        for key, byk in odd_runs.items():
            for k, e in byk.items():
                ee = eps_runs.get(key, {}).get(k)
                if ee and "lowest_odd" in ee and ee["N"] == e["N"]:
                    cmp_.append(float(abs(mp.mpf(e["mu_odd"]) / mp.mpf(ee["lowest_odd"]) - 1)))
        say("  %d odd-block runs for %d cases; largest relative residual %.1e; against 'lowest_odd' of the both-block eps runs of the same size: %d cases,"
            " largest relative difference %.1e" % (n_odd, len(odd_runs), worst_o, len(cmp_), max(cmp_) if cmp_ else float("nan")))
        so_mu, so_m = steps_stat(lnmu), steps_stat(mfit)
        for label, st in (("ln mu", so_mu), ("m_fit", so_m)):
            say("  steps of %-5s from kappa to 2 kappa: " % label + "; ".join("%d->%d: %.4f +- %.4f (%d cases)" % (k, 2 * k, st[k]["mean"], st[k]["sd"], st[k]["n"]) for k in sorted(st)))
        Co_mu, Eo_mu = cumulative(so_mu)
        Co_m, Eo_m = cumulative(so_m)
        say("  mu(kappa)/mu(limit): " + ", ".join("%d: %.4f +- %.4f" % (k, math.exp(Co_mu[k]), Eo_mu[k]) for k in sorted(Co_mu))
            + ";   m_fit(kappa) - m_fit(limit): " + ", ".join("%d: %.3f +- %.3f" % (k, Co_m[k], Eo_m[k]) for k in sorted(Co_m)))
        odd["runs"] = n_odd
        odd["largest_relative_residual"] = worst_o
        odd["against_lowest_odd_of_eps_runs"] = {"cases": len(cmp_), "max_relative_difference": max(cmp_) if cmp_ else None}
        odd["matrix_size_steps"] = {"ln_mu": {str(k): v for k, v in so_mu.items()}, "m_fit": {str(k): v for k, v in so_m.items()}}
        odd["matrix_size_correction"] = {"mu_factor": {str(k): {"mu_kappa_over_mu_limit": math.exp(Co_mu[k]), "relative_error": Eo_mu[k]} for k in sorted(Co_mu)},
                                         "m_fit": {str(k): {"correction": Co_m[k], "error": Eo_m[k]} for k in sorted(Co_m)}}
        olim = {}
        for key in lnmu:
            kmax = max(k for k in lnmu[key] if k in KDOUBLE)
            olim[key] = {"kappa_used": kmax, "ln_mu": lnmu[key][kmax] - Co_mu[kmax], "ln_mu_err": Eo_mu[kmax],
                         "m_fit": mfit[key][kmax] - Co_m[kmax], "m_fit_err": Eo_m[kmax]}
        say("9a. Eigenvalue law of the odd state, limit of a large matrix: ln mu = -4 pi d + beta ln d + const (plain least squares, errors from the scatter)")
        ofit = {}
        for name in names:
            ds = sorted(d for (nm, d) in olim if nm == name)
            if len(ds) < 4:
                continue
            da = np.array(ds, dtype=float)
            lm = np.array([olim[(name, d)]["ln_mu"] for d in ds])
            y = lm + 4 * math.pi * da
            m_p = pred_n[name] + 2
            out = {"d": ds, "kappa_used": [olim[(name, d)]["kappa_used"] for d in ds], "ln_mu_limit": lm.tolist(),
                   "mu_times_exp_4pid": np.exp(y).tolist(), "pred_index": m_p, "fits": {},
                   "m_limit": [olim[(name, d)]["m_fit"] for d in ds]}
            say("  %-5s predicted power %.1f (index %d)" % (name, m_p + 0.5, m_p))
            for lab, dmin in (("d>=5", 5), ("d>=8", 8), ("d>=10", 10)):
                s_ = da >= dmin
                if s_.sum() < 4:
                    continue
                coef, se, resid = linfit(np.vstack([np.log(da[s_]), np.ones(s_.sum())]).T, y[s_])
                c3, se3, _ = linfit(np.vstack([-da[s_], np.log(da[s_]), np.ones(s_.sum())]).T, lm[s_])
                lr = lm[s_] - np.array([ln_delta_n(m_p, d) for d in da[s_]])
                out["fits"][lab] = {"n_points": int(s_.sum()), "beta": float(coef[0]), "beta_se": float(se[0]), "const": float(math.exp(coef[1])),
                                    "ln_const": float(coef[1]), "ln_const_se": float(se[1]), "rms_residual_ln": float(np.sqrt(np.mean(resid ** 2))),
                                    "beta_minus_predicted": float(coef[0] - m_p - 0.5), "free_rate_over_4pi": float(c3[0] / (4 * math.pi)),
                                    "free_rate_over_4pi_se": float(se3[0] / (4 * math.pi)), "free_beta": float(c3[1]), "free_beta_se": float(se3[1]),
                                    "rho_pred_index_geometric_mean": float(math.exp(lr.mean())), "rho_pred_index_sd_ln": float(lr.std(ddof=1))}
                f = out["fits"][lab]
                say("        fit %-5s (%2d cut-offs): beta = %.2f +- %.2f, rms of ln mu %.3f;  rate free: rate/(4 pi) = %.4f +- %.4f with beta = %.2f +- %.2f;"
                    "  power fixed at %.1f: mu/delta_%d = %.2f (sd of ln %.2f)" % (lab, f["n_points"], f["beta"], f["beta_se"], f["rms_residual_ln"],
                                                                                f["free_rate_over_4pi"], f["free_rate_over_4pi_se"], f["free_beta"], f["free_beta_se"],
                                                                                m_p + 0.5, m_p, f["rho_pred_index_geometric_mean"], f["rho_pred_index_sd_ln"]))
            ofit[name] = out
        odd["eigenvalue_law"] = ofit
        # ratio odd / even at the same matrix size (kappa = 8): the factor exp(-4 pi d) and a part of the scatter drop out
        say("9b. Ratio mu(odd state)/eps(lowest state) at the same matrix size (kappa = 8): ln ratio = gamma ln d + const; predicted gamma = 2"
            " (indices n and n + 2: delta_(n+2)/delta_n = 64 (2 pi d)^2 / ((n+1)(n+2)))")
        orat = {}
        for name in names:
            ds = sorted(d for (nm, d) in lnmu if nm == name and 8 in lnmu[(nm, d)] and (nm, d) in lneps and 8 in lneps[(nm, d)])
            if len(ds) < 4:
                continue
            da = np.array(ds, dtype=float)
            lr = np.array([lnmu[(name, d)][8] - lneps[(name, d)][8] for d in ds])
            n_p = pred_n[name]
            pr = np.log(64 * (2 * math.pi * da) ** 2 / ((n_p + 1) * (n_p + 2)))
            out = {"d": ds, "ratio": np.exp(lr).tolist(), "ratio_over_predicted_ladder_ratio": np.exp(lr - pr).tolist(), "fits": {}}
            for lab, dmin in (("d>=5", 5), ("d>=8", 8), ("d>=10", 10)):
                s_ = da >= dmin
                coef, se, resid = linfit(np.vstack([np.log(da[s_]), np.ones(s_.sum())]).T, lr[s_])
                out["fits"][lab] = {"n_points": int(s_.sum()), "gamma": float(coef[0]), "gamma_se": float(se[0]), "rms_residual_ln": float(np.sqrt(np.mean(resid ** 2))),
                                    "ratio_over_predicted_mean": float(np.exp(np.mean((lr - pr)[s_]))), "ratio_over_predicted_sd_ln": float(np.std((lr - pr)[s_], ddof=1))}
            orat[name] = out
            say("  %-5s " % name + ";  ".join("%s: gamma = %.2f +- %.2f (rms %.3f), ratio/predicted = %.3f (sd of ln %.3f)" % (
                lab, f["gamma"], f["gamma_se"], f["rms_residual_ln"], f["ratio_over_predicted_mean"], f["ratio_over_predicted_sd_ln"]) for lab, f in out["fits"].items()))
        odd["ratio_odd_over_even_kappa_8"] = orat
        # the form of rStation paper 80 for odd characters
        say("9c. The form of rStation paper 80 for real odd characters: C(d) = -ln mu - 4 pi d + (9/2) ln d (they report C = -11.4 +- 0.3, ten runs);"
            " and the same with the power 7/2 (index 3)")
        rst = {}
        allC, allq, alld, ally = [], [], [], []
        for name in ("chi3", "chi4", "chi7"):
            ds = sorted(d for (nm, d) in olim if nm == name)
            if not ds:
                continue
            q = {"chi3": 3, "chi4": 4, "chi7": 7}[name]
            C92 = [-olim[(name, d)]["ln_mu"] - 4 * math.pi * d + 4.5 * math.log(d) for d in ds]
            C72 = [-olim[(name, d)]["ln_mu"] - 4 * math.pi * d + 3.5 * math.log(d) for d in ds]
            rst[name] = {"d": ds, "C_with_9_over_2": C92, "C_with_7_over_2": C72}
            say("  %-5s C with 9/2:  " % name + "  ".join("%d: %.2f" % (d, v) for d, v in zip(ds, C92)))
            say("        C with 7/2:  " + "  ".join("%d: %.2f" % (d, v) for d, v in zip(ds, C72)))
            for d, v in zip(ds, C92):
                allC.append(v), allq.append(q), alld.append(d), ally.append(-olim[(name, d)]["ln_mu"] - 4 * math.pi * d)
        if allC:
            allC, allq, alld, ally = np.array(allC), np.array(allq, dtype=float), np.array(alld, dtype=float), np.array(ally)
            summ = {}
            for lab, lo_, hi_ in (("d 4..20", 4, 20), ("d 4..8", 4, 8), ("d 5..10", 5, 10), ("d 8..13", 8, 13), ("d 10..20", 10, 20)):
                s_ = (alld >= lo_) & (alld <= hi_)
                c72 = ally[s_] + 3.5 * np.log(alld[s_])
                summ[lab] = {"n": int(s_.sum()), "C_9_over_2_mean": float(allC[s_].mean()), "C_9_over_2_sd": float(allC[s_].std(ddof=1)),
                             "C_9_over_2_min": float(allC[s_].min()), "C_9_over_2_max": float(allC[s_].max()),
                             "C_7_over_2_mean": float(c72.mean()), "C_7_over_2_sd": float(c72.std(ddof=1))}
                say("  all three odd characters, %-8s (%2d values): C with 9/2 = %.2f, sd %.2f (from %.2f to %.2f);  C with 7/2 = %.2f, sd %.2f" % (
                    lab, summ[lab]["n"], summ[lab]["C_9_over_2_mean"], summ[lab]["C_9_over_2_sd"], summ[lab]["C_9_over_2_min"], summ[lab]["C_9_over_2_max"],
                    summ[lab]["C_7_over_2_mean"], summ[lab]["C_7_over_2_sd"]))
            rst["summary"] = summ
            # the same at a small matrix (kappa = 4, about the size of the full runs), not corrected
            c4 = np.array([-lnmu[(nm, int(d))][4] - 4 * math.pi * d + 4.5 * math.log(d) for nm in ("chi3", "chi4", "chi7")
                           for d in sorted(dd_ for (n_, dd_) in lnmu if n_ == nm) if 4 in lnmu[(nm, int(d))]])
            d4 = np.array([d for nm in ("chi3", "chi4", "chi7") for d in sorted(dd_ for (n_, dd_) in lnmu if n_ == nm) if 4 in lnmu[(nm, int(d))]], dtype=float)
            k4 = {}
            for lab, lo_, hi_ in (("d 4..20", 4, 20), ("d 5..10", 5, 10), ("d 8..13", 8, 13)):
                s_ = (d4 >= lo_) & (d4 <= hi_)
                k4[lab] = {"n": int(s_.sum()), "C_9_over_2_mean": float(c4[s_].mean()), "C_9_over_2_sd": float(c4[s_].std(ddof=1))}
            rst["summary_at_kappa_4_not_corrected"] = k4
            say("  the same at kappa = 4 (not corrected to a large matrix): " + ";  ".join("%s: C with 9/2 = %.2f, sd %.2f (%d values)" % (
                lab, v["C_9_over_2_mean"], v["C_9_over_2_sd"], v["n"]) for lab, v in k4.items()))
            free = {}
            for lab, lo_, hi_ in (("d 4..20", 4, 20), ("d 5..10", 5, 10), ("d 8..20", 8, 20), ("d 10..20", 10, 20)):
                s_ = (alld >= lo_) & (alld <= hi_)
                coef, se, resid = linfit(np.vstack([np.log(alld[s_]), np.log(allq[s_]), np.ones(s_.sum())]).T, ally[s_])
                free[lab] = {"n": int(s_.sum()), "alpha": float(coef[0]), "alpha_se": float(se[0]), "beta_q": float(coef[1]), "beta_q_se": float(se[1]),
                             "C": float(coef[2]), "C_se": float(se[2]), "rms": float(np.sqrt(np.mean(resid ** 2)))}
                say("  free fit -ln mu - 4 pi d = alpha ln d + beta ln q + C, %-8s (%2d values): alpha = %.2f +- %.2f, beta = %.2f +- %.2f, C = %.2f +- %.2f, rms %.2f"
                    "   (rStation: alpha = -3.8, beta = +0.4)" % (lab, free[lab]["n"], coef[0], se[0], coef[1], se[1], coef[2], se[2], free[lab]["rms"]))
            rst["free_fit"] = free
        odd["rstation_form_odd_characters"] = rst
        # index of the odd state from its shape
        say("9d. Index m of the odd state from its shape (0.1 <= x <= 0.8), corrected to a large matrix; predicted n + 2")
        osh = {}
        for name in names:
            ds = sorted(d for (nm, d) in olim if nm == name)
            if not ds:
                continue
            ml = np.array([olim[(name, d)]["m_fit"] for d in ds])
            da = np.array(ds, dtype=float)
            out = {"d": ds, "m_limit": ml.tolist(), "m_at_kappa_8": [mfit[(name, d)].get(8) for d in ds], "predicted": pred_n[name] + 2, "fits": {}}
            say("  %-5s predicted %d;  d: m  " % (name, pred_n[name] + 2) + "  ".join("%d: %.2f" % (d, v) for d, v in zip(ds, ml)))
            for lab, dmin in (("d>=8", 8), ("d>=10", 10)):
                s_ = da >= dmin
                if s_.sum() < 4:
                    continue
                c_, se_, r_ = linfit(np.vstack([np.ones(s_.sum()), 1 / da[s_]]).T, ml[s_])
                out["fits"][lab] = {"n_points": int(s_.sum()), "mean": float(ml[s_].mean()), "sd": float(ml[s_].std(ddof=1)), "m_inf": float(c_[0]),
                                    "m_inf_se": float(se_[0]), "s": float(c_[1]), "s_se": float(se_[1])}
                f = out["fits"][lab]
                say("        %-5s (%2d cut-offs): mean %.2f, sd %.2f;  m(d) = m_inf + s/d: m_inf = %.2f +- %.2f, s = %.1f +- %.1f" % (
                    lab, f["n_points"], f["mean"], f["sd"], f["m_inf"], f["m_inf_se"], f["s"], f["s_se"]))
            osh[name] = out
        odd["index_from_shape"] = osh
        # the ladder in the full runs: lowest eigenvalues of both blocks against delta of the predicted indices
        say("9e. The first four levels in the full runs (even 1, odd 1, even 2, odd 2; kappa as in table 1): each ratio of neighbours over"
            " delta_(m+2)/delta_m with m = n, n+2, n+4")
        lad = {}
        for (name, d), e in sorted(runs.items(), key=lambda t: (NAMES.index(t[0][0]), t[0][1])):
            if d < 13 or "approx_even" not in e or "approx_odd" not in e:
                continue
            ev = [mp.mpf(v) for v in e["approx_even"][:2]]
            ov = [mp.mpf(v) for v in e["approx_odd"][:2]]
            lv = [ev[0], ov[0], ev[1], ov[1]]
            n_p = pred_n[name]
            rr = []
            for i in range(3):
                m_ = n_p + 2 * i
                pred = 64 * (2 * math.pi * d) ** 2 / ((m_ + 1) * (m_ + 2))
                rr.append(float(lv[i + 1] / lv[i]) / pred)
            lad["%s_d%d" % (name, d)] = {"levels": [mp.nstr(v, 6) for v in lv], "ratios_over_predicted": rr}
            say("  %-5s d=%2d: levels %s;  ratios over predicted: %s" % (name, d, ", ".join(mp.nstr(v, 4) for v in lv), ", ".join("%.3f" % v for v in rr)))
        odd["ladder_full_runs"] = lad
    res["odd_sector"] = odd

    (OUT / "summary.json").write_text(json.dumps(res, indent=1))

    # ---------------------------------------------------------------- figures
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 10, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "legend.fontsize": 8,
    })
    fig, ax = plt.subplots(2, 3, figsize=(18, 10))
    ax = ax.ravel()
    xg = np.linspace(0, 0.999, 400)
    dd = 20
    # A: leading term
    ax[0].plot(xg, g_closed(xg), color=TEXT_2, lw=1.0, ls="--", label="formula g(x)")
    for name in names:
        if (name, dd) in lim:
            s = shp[(name, dd, lim[(name, dd)]["kappa_used"])]
            step = max(1, len(s["x"]) // 30)
            ax[0].plot(s["x"][::step], (s["raw"] / dd)[::step], ls="none", marker=MARK[name], ms=4, mfc="none", mew=1.0,
                       color=COLORS[name], label=LABEL[name])
    ax[0].set_xlabel("x = t / (4 pi d),  d = c / q")
    ax[0].set_ylabel("ln[ (F/F(0)) / (Lambda/Lambda(0)) ] / d")
    ax[0].set_title("A. Shape of the lowest state against the curve g, d = 20", loc="left", fontsize=11)
    ax[0].legend()
    # B: next term as a local index
    for nval, lab in ((4, "predicted: 4 (zeta)"), (1, "1 (odd)"), (0, "0 (even)")):
        ax[1].axhline(nval, color=TEXT_2, lw=0.8, ls=":")
        ax[1].text(0.905, nval + 0.08, lab, color=TEXT_2, fontsize=8, ha="right")
    for name in names:
        if (name, dd) in lim:
            k = lim[(name, dd)]["kappa_used"]
            s = shp[(name, dd, k)]
            sel_ = (s["x"] >= 0.1) & (s["x"] <= 0.9)
            a_, b_ = lcos(s["x"][sel_])
            ax[1].plot(s["x"][sel_], (s["R"][sel_] - 0.5 * b_) / a_ - 0.5, lw=1.0, color=COLORS[name],
                       label="%s, kappa = %d" % (LABEL[name], k))
    ax[1].set_xlabel("x = t / (4 pi d)")
    ax[1].set_ylabel("index n that fits the next term at x")
    ax[1].set_ylim(-0.6, 7.5)
    ax[1].set_title("B. Next term at d = 20, written as an index n", loc="left", fontsize=11)
    ax[1].legend(loc="upper left", ncol=2)
    # C: K/(N2 C) along the zeros
    for name in names:
        if (name, dd) in zer:
            z = zer[(name, dd)]
            sel_ = z["x"] < 0.95
            ax[2].plot(z["x"][sel_], np.exp(z["lnK_p"][sel_]) / (N2[name] * np.abs(z["C"][sel_])), lw=1.0, color=COLORS[name], label=LABEL[name])
    ax[2].axhline(1.0, color=TEXT_2, lw=0.8, ls=":")
    ax[2].set_xlabel("x = height of the zero / (4 pi d)")
    ax[2].set_ylabel("K / (N2 C_k)")
    ax[2].set_title("C. Error of every zero against the full law, d = 20", loc="left", fontsize=11)
    ax[2].legend()
    # D: errors (power of ten)
    for name in names:
        if (name, dd) in zer:
            z = zer[(name, dd)]
            ax[3].plot(z["x"], z["lnerr"] / math.log(10), lw=1.0, color=COLORS[name], label=LABEL[name])
    ax[3].axvline(1.0, color=TEXT_2, lw=0.8, ls=":")
    ax[3].set_xlabel("x = height of the zero / (4 pi d)")
    ax[3].set_ylabel("log10 |z - gamma|")
    ax[3].set_title("D. Size of the zero errors, d = 20", loc="left", fontsize=11)
    ax[3].legend()
    # E: end of the method
    for name in names:
        if (name, dd) in zer:
            z = zer[(name, dd)]
            ax[4].plot(z["x"][:-1], np.exp(z["lnerr"][:-1]) / np.diff(z["gam"]), lw=1.0, color=COLORS[name], label=LABEL[name])
    ax[4].axvline(1.0, color=TEXT_2, lw=0.8, ls=":")
    ax[4].axhline(0.5, color=TEXT_2, lw=0.8, ls=":")
    ax[4].set_yscale("log")
    ax[4].set_ylim(1e-8, 5)
    ax[4].set_xlim(0.6, 1.16)
    ax[4].set_xlabel("x = height of the zero / (4 pi d)")
    ax[4].set_ylabel("|error| / distance to the next zero")
    ax[4].set_title("E. The method ends near t = 4 pi d, d = 20", loc="left", fontsize=11)
    ax[4].legend(loc="lower right")
    # F: eps
    for name in dfit:
        ds = dfit[name]["d"]
        f_ = dfit[name]["fits"].get("d>=8") or list(dfit[name]["fits"].values())[0]
        ax[5].plot(ds, dfit[name]["eps_times_exp_4pid"], marker=MARK[name], ms=4, mfc="none", mew=1.0, lw=1.0, color=COLORS[name],
                   label="%s: power %.2f (predicted %.1f)" % (LABEL[name], f_["beta"], pred_n[name] + 0.5))
    ax[5].set_xscale("log")
    ax[5].set_yscale("log")
    ax[5].set_xticks([4, 5, 6, 8, 10, 13, 16, 20])
    ax[5].set_xticks([], minor=True)
    ax[5].set_xticklabels(["4", "5", "6", "8", "10", "13", "16", "20"])
    ax[5].set_xlabel("d = c / q")
    ax[5].set_ylabel("eps x exp(4 pi d), limit of a large matrix")
    ax[5].set_title("F. Lowest eigenvalue against d (power fitted for d >= 8)", loc="left", fontsize=11)
    ax[5].legend()
    for a in ax:
        a.grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_characters.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(1, 3, figsize=(20, 5.4))
    for key in (("zeta", 5), ("chi4", 5), ("chi5", 5), ("zeta", 8), ("chi4", 8), ("chi5", 8)):
        if key not in lneps:
            continue
        ks = sorted(lneps[key])
        ref = lneps[key][ks[-1]]
        ax[0].plot(ks[:-1], [math.expm1(lneps[key][k] - ref) for k in ks[:-1]], lw=1.0, ls="-" if key[1] == 5 else "--",
                   marker=MARK[key[0]], ms=4, mfc="none", mew=1.0, color=COLORS[key[0]], label="%s, d = %d" % (LABEL[key[0]], key[1]))
    kk = np.array([4.0, 128.0])
    ax[0].plot(kk, 1.2 / kk, color=TEXT_2, lw=0.8, ls=":", label="1.2 / kappa (for the eye)")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xticks([4, 8, 16, 32, 64, 128])
    ax[0].set_xticks([], minor=True)
    ax[0].set_xticklabels(["4", "8", "16", "32", "64", "128"])
    ax[0].set_xlabel("kappa = N / (d ln c)")
    ax[0].set_ylabel("eps(kappa) / eps(largest kappa) - 1")
    ax[0].set_title("A. The lowest eigenvalue against the matrix size", loc="left", fontsize=11)
    for a_ in (ax[1], ax[2]):
        for nval, lab in ((4, "predicted 4 (zeta)"), (1, "1 (odd)"), (0, "0 (even)")):
            a_.annotate(lab, xy=(0.995, nval), xycoords=("axes fraction", "data"), xytext=(0, 3), textcoords="offset points",
                        ha="right", va="bottom", fontsize=8, color=TEXT_2)
    ax[0].legend()
    for name in names:
        for d, ls in ((13, "-"), (20, "--")):
            if (name, d) in nfit:
                ks = [k for k in sorted(nfit[(name, d)]) if k in KDOUBLE]
                ax[1].plot(ks, [nfit[(name, d)][k] for k in ks], lw=1.0, ls=ls, marker=MARK[name], ms=4, mfc="none", mew=1.0,
                           color=COLORS[name], label=LABEL[name] if d == 13 else None)
    for nval in (4, 1, 0):
        ax[1].axhline(nval, color=TEXT_2, lw=0.8, ls=":")
    ax[1].set_xscale("log")
    ax[1].set_xticks([4, 8, 16, 32])
    ax[1].set_xticks([], minor=True)
    ax[1].set_xticklabels(["4", "8", "16", "32"])
    ax[1].set_xlabel("kappa = N / (d ln c)")
    ax[1].set_ylabel("fitted index n")
    ax[1].plot([], [], color=TEXT_2, lw=1.0, ls="-", label="full line: d = 13")
    ax[1].plot([], [], color=TEXT_2, lw=1.0, ls="--", label="dashed line: d = 20")
    ax[1].set_ylim(-0.3, 8.2)
    ax[1].set_title("B. The fitted index against the matrix size", loc="left", fontsize=11)
    ax[1].legend(ncol=2, loc="upper right")
    for name in names:
        ax[2].plot(nscan[name]["d"], nscan[name]["n_limit"], lw=1.0, marker=MARK[name], ms=4, mfc="none", mew=1.0, color=COLORS[name], label=LABEL[name])
    for nval in (4, 1, 0):
        ax[2].axhline(nval, color=TEXT_2, lw=0.8, ls=":")
    ax[2].set_xticks([4, 6, 8, 10, 12, 14, 16, 18, 20])
    ax[2].set_xlabel("d = c / q")
    ax[2].set_ylabel("fitted index n, limit of a large matrix")
    ax[2].set_ylim(-0.3, 8.2)
    ax[2].set_title("C. The fitted index against the cut-off, limit of a large matrix", loc="left", fontsize=11)
    ax[2].legend(ncol=2, loc="upper right")
    for a in ax:
        a.grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig2_matrix_size.png", dpi=150)
    plt.close(fig)
    if odd.get("rstation_form_odd_characters"):
        rst = odd["rstation_form_odd_characters"]
        fig, ax = plt.subplots(1, 3, figsize=(20, 5.4))
        ax[0].axhspan(-11.7, -11.1, color=GRID, lw=0)
        ax[0].axhline(-11.4, color=TEXT_2, lw=0.8, ls=":")
        ax[0].annotate("grey band: rStation paper 80, C = -11.4 +- 0.3", xy=(0.99, -11.7), xycoords=("axes fraction", "data"), xytext=(0, -4),
                       textcoords="offset points", ha="right", va="top", fontsize=8, color=TEXT_2)
        for name in ("chi3", "chi4", "chi7"):
            if name in rst:
                ax[0].plot(rst[name]["d"], rst[name]["C_with_9_over_2"], lw=1.0, marker=MARK[name], ms=4, mfc="none", mew=1.0, color=COLORS[name], label=LABEL[name])
                ax[1].plot(rst[name]["d"], rst[name]["C_with_7_over_2"], lw=1.0, marker=MARK[name], ms=4, mfc="none", mew=1.0, color=COLORS[name], label=LABEL[name])
        ax[0].set_ylabel("-ln mu - 4 pi d + (9/2) ln d")
        ax[0].set_title("A. Lowest odd-block eigenvalue mu, power 9/2 taken out", loc="left", fontsize=11)
        ax[1].set_ylabel("-ln mu - 4 pi d + (7/2) ln d")
        ax[1].set_title("B. The same with the power 7/2 (index 3)", loc="left", fontsize=11)
        lo_ = min(min(rst[n]["C_with_7_over_2"]) for n in ("chi3", "chi4", "chi7") if n in rst)
        ax[1].set_ylim(lo_ - 0.45, lo_ - 0.45 + (ax[0].get_ylim()[1] - ax[0].get_ylim()[0]))
        for name in names:
            if name in odd["ratio_odd_over_even_kappa_8"]:
                o_ = odd["ratio_odd_over_even_kappa_8"][name]
                ax[2].plot(o_["d"], o_["ratio_over_predicted_ladder_ratio"], lw=1.0, marker=MARK[name], ms=4, mfc="none", mew=1.0, color=COLORS[name], label=LABEL[name])
        ax[2].set_ylim(0, 1.3)
        ax[2].set_ylabel("[mu / eps] / [delta_(n+2) / delta_n]")
        ax[2].set_title("C. Odd-block level over lowest level, against the ladder n, n + 2", loc="left", fontsize=11)
        for a in ax:
            a.set_xticks([4, 6, 8, 10, 12, 14, 16, 18, 20])
            a.set_xlabel("d = c / q")
            a.grid(True, color=GRID, lw=0.6)
        ax[0].legend(loc="lower right")
        ax[1].legend(loc="upper right")
        ax[2].legend(ncol=3, loc="upper center")
        fig.tight_layout()
        fig.savefig(OUT / "fig3_odd_sector.png", dpi=150)
        plt.close(fig)
    say()
    say("figures: results/exp26/fig1_characters.png, results/exp26/fig2_matrix_size.png, results/exp26/fig3_odd_sector.png")
    say("done")
    (OUT / "run_analysis.log").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
