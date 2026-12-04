"""Experiment 16, step 6: the pole term, the breakdown point, the taper's own pole term, LeClair's rule.

    PYTHONPATH=src:experiments NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp16_pole.py

Needs results/exp16/explicit_*.npz and the stored files of experiment 6.

(a) Size of the pole error. The sharp prime sum equals the band-limited staircase of the zeros minus
    P(t, X) = (1/pi) Im E1((-1/2 + i t) ln X), about -sqrt(X) cos(t ln X) / (pi t ln X). To first order
    this moves the estimate of a zero by P / m gaps, m(u) = 2u (u >= 1) or 1 + u^2 (u < 1) being the
    mean slope of the band-limited staircase per gap. Measured: (formula with pole - formula without)
    zero by zero, against P(gamma, X) / m(u).
(b) Breakdown point. The rms of P / m is sqrt(X) / (sqrt(2) pi t ln X 2u). It equals the large-u
    random-matrix error 1 / (4 sqrt(3) pi u^2) at X_b(t) = (t ln(t / 2 pi))^2 / 6 (the constant is
    computed in the code). All (zero, X) pairs with u >= 1 are binned by X / X_b(t).
(c) Gonek's taper has its own pole term: the average of P(t, e^y) over ln X <= y <= 2 ln X,
        T(t, X) = (1/pi) Im [ 2 E1(2 c L) - E1(c L) - (exp(-2 c L) - exp(-c L)) / (c L) ],  c = -1/2 + i t, L = ln X.
    The tapered sums are recomputed for zeros 1 to 2000 and the estimate is repeated with T added.
(d) LeClair's rule for the Euler product with N primes, error = cos(t ln p_N) / (pi sqrt(ln N)):
    the stored comparison of experiment 6 (results/exp6/summary.json), collected in one table.

Output: results/exp16/pole.json
"""

from __future__ import annotations

import json

import numpy as np
from scipy.special import exp1

from zv import RESULTS
from zv import primesum as ps

import exp16_common as c

LIMIT = 1 / (4 * np.sqrt(3) * np.pi)          # large-u random-matrix error times u^2
X_BREAK_CONST = (2 * np.sqrt(2) * np.pi * LIMIT) ** 2   # X_b = const * t^2 ln^2(t / 2 pi)
R_EDGES = [-5, -4, -3, -2.5, -2, -1.5, -1, -0.5, 0, 0.5, 1, 2]


def slope(u):
    return np.where(u >= 1, 2 * u, 1 + u * u)


def pole(t, L):
    return np.imag(exp1((-0.5 + 1j * t) * L)) / np.pi


def taper_pole(t, L):
    cL = (-0.5 + 1j * t) * L
    return np.imag(2 * exp1(2 * cL) - exp1(cL) - (np.exp(-2 * cL) - np.exp(-cL)) / cL) / np.pi


def main():
    res = {"x_break_constant": float(X_BREAK_CONST), "shift": [], "breakdown_bins": [], "window_minimum": [], "taper": [], "leclair": []}
    pairs = {k: [] for k in ("r", "prime", "zeros", "u")}
    print(f"X_b(t) = {X_BREAK_CONST:.4f} t^2 ln^2(t / 2 pi)")
    print("\n(a) pole shift zero by zero: measured (with pole - without) against P / m")
    print("    window        X    rms measured  rms predicted  ratio   correlation   simple formula")
    for label in c.LOW + ["1e4"]:
        s = c.stored(label)
        ex = np.load(c.OUT / f"explicit_{label}.npz")
        zero, logt = s["zero"], s["logt"]
        best = min(c.CUTS, key=lambda X: c.rms(s[f"sharp_{X}"]))
        gm = float(np.exp(np.mean(np.log(zero))))
        res["window_minimum"].append({"window": label, "best_X": best, "rms_at_best": c.rms(s[f"sharp_{best}"]),
                                      "X_break_at_first_zero": float(X_BREAK_CONST * zero[0] ** 2 * logt[0] ** 2),
                                      "X_break_at_geometric_mean_height": float(X_BREAK_CONST * gm**2 * np.log(gm / (2 * np.pi)) ** 2),
                                      "X_break_at_last_zero": float(X_BREAK_CONST * zero[-1] ** 2 * logt[-1] ** 2)})
        for X in c.CUTS:
            L = float(np.log(c.largest_prime_power(X) + 0.5))
            u = L / logt
            d = ex[f"formula_{X}"] - ex[f"recipe_{X}"]
            pred = pole(zero, L) / slope(u)
            simple = np.sqrt(np.mean((np.exp(L / 2) / (np.sqrt(2) * np.pi * zero * L * slope(u))) ** 2))
            ok = np.isfinite(d)
            row = {"window": label, "X": X, "rms_measured": c.rms(d), "rms_predicted": c.rms(pred), "rms_simple_formula": float(simple),
                   "correlation": float(np.corrcoef(d[ok], pred[ok])[0, 1])}
            res["shift"].append(row)
            if c.rms(pred) > 2e-4:
                print(f"  {label:>9} {X:>8}   {row['rms_measured']:.5f}      {row['rms_predicted']:.5f}     {row['rms_measured'] / row['rms_predicted']:.3f}    {row['correlation']:.3f}        {simple:.5f}")
            pairs["r"].append(np.log10(np.exp(L) / (X_BREAK_CONST * zero**2 * logt**2)))
            pairs["prime"].append(s[f"sharp_{X}"])
            pairs["zeros"].append(ex[f"recipe_{X}"])
            pairs["u"].append(u)
    P = {k: np.concatenate(v) for k, v in pairs.items()}
    print("\n(b) all (zero, X) pairs with u >= 1 of zeros 1-2000 and 10^4-11000, binned by X / X_b(t)")
    print("   log10(X/X_b)    pairs   prime sum   zeros only   ratio   expected sqrt(1 + X/X_b)")
    for lo, hi in zip(R_EDGES[:-1], R_EDGES[1:]):
        m = (P["r"] >= lo) & (P["r"] < hi) & (P["u"] >= 1)
        if m.sum() < 50:
            continue
        a, b = c.rms(P["prime"][m]), c.rms(P["zeros"][m])
        expected = float(np.sqrt(np.mean(1 + 10 ** P["r"][m])))
        res["breakdown_bins"].append({"lo": lo, "hi": hi, "pairs": int(m.sum()), "prime_sum_rms": a, "zeros_only_rms": b,
                                      "ratio": a / b, "median_ratio": c.med(P["prime"][m]) / c.med(P["zeros"][m]), "expected": expected})
        print(f"   {lo:5.1f} to {hi:4.1f}  {int(m.sum()):6d}    {a:.5f}     {b:.5f}    {a / b:6.3f}    {expected:.3f}     (median ratio {c.med(P['prime'][m]) / c.med(P['zeros'][m]):.3f})")
    print("\n    window: cut-off with the smallest prime-sum error, and X_b at the first zero / geometric mean height / last zero")
    for r in res["window_minimum"]:
        print(f"  {r['window']:>9}  best X = {r['best_X']:>8} (rms {r['rms_at_best']:.5f})   X_b = {r['X_break_at_first_zero']:.3g} / {r['X_break_at_geometric_mean_height']:.3g} / {r['X_break_at_last_zero']:.3g}")

    print("\n(c) Gonek's taper with its own pole term (X = Gonek's parameter, weights reach X^2)")
    print("    window        X    stored     recomputed   with taper pole term   first zero of the window: before / after")
    for label in c.LOW:
        s = c.stored(label)
        zero, gap, index = s["zero"], s["gap"], s["index"]
        dt = gap.min() / 32
        t0 = max(9.0, zero[0] - 2.5 * gap[0])
        npts = int(np.ceil((zero[-1] + 2.5 * gap[-1] - t0) / dt)) + 1
        S = c.PrimeSums(t0, dt, npts, [float(X) for X in c.CUTS_GONEK] + [float(X) ** 2 for X in c.CUTS_GONEK])
        smooth = ps.smooth_count(S.t)
        for X in c.CUTS_GONEK:
            g = S.gonek(float(X))
            e0, _ = c.zero_errors(S.t, smooth + g, zero, index)
            e1, _ = c.zero_errors(S.t, smooth + g + taper_pole(S.t, np.log(float(X))), zero, index)
            row = {"window": label, "X": X, "stored": c.rms(s[f"gonek_{X}"]), "recomputed": c.rms(e0), "with_taper_pole_term": c.rms(e1),
                   "median_before": c.med(e0), "median_after": c.med(e1), "first_zero_before": float(e0[0]), "first_zero_after": float(e1[0])}
            res["taper"].append(row)
            print(f"  {label:>9} {X:>8}   {row['stored']:.5f}    {row['recomputed']:.5f}     {row['with_taper_pole_term']:.5f}           {e0[0]:+.5f} / {e1[0]:+.5f}")

    print("\n(d) LeClair's rule (stored comparison of experiment 6; Euler product with N primes)")
    print("    window        X   primes  measured rms  rule rms  correlation  N < t^2")
    summ = json.loads((RESULTS / "exp6" / "summary.json").read_text())
    for w in summ["windows"]:
        for r in w.get("leclair_rule", []):
            if r["X"] in (30, 100, 1000, 10**4, 10**5, 10**6, 10**7):
                res["leclair"].append({"window": w["window"], **r})
                print(f"  {w['window']:>9} {r['X']:>8} {r['primes']:>7}    {r['measured_rms']:.4f}      {r['rule_rms']:.4f}     {r['correlation_with_rule']:+.2f}       {r['inside_stated_range']}")
    (c.OUT / "pole.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
