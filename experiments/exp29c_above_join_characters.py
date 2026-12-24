"""Experiment 29c: the formula for the levels above the end, tested on Dirichlet characters.

Run (a few minutes, well under 1 GB):

    PYTHONPATH=src ./.venv/bin/python experiments/exp29c_above_join_characters.py

Input: the ground states stored by experiment 26 (results/exp26/runs/<family>_d*_c*_N*_p*.json:
the vector "xi", the window length "L", and the zeros of the transform below 1.2 x 4 pi d).
Output: results/exp29/above_join_characters.json and a printed table.

The formula of FINDINGS F29.7 says that zero number k of the transform F sits at ring position k + m,

    m(x) = 2 d [ e^{-w} - cosh(w) ln(1 + e^{-2w}) ] - (2n+1)/(4 pi) arcsin(1/x) + r0,   x = t/(4 pi d) = cosh w,

with d = cut-off / conductor and n the prolate index of the lowest state: n = 4 for zeta, 1 for odd
characters, 0 for even characters (experiment 26).  So the second term should be 0.716, 0.239 and
0.080 times arcsin(1/x): a test of the index that is independent of experiment 26.

Method: F(t) = sin(tL/2) S(t), S(t) = sum over j of xi_j / (t - t_j), t_j = 2 pi j / L.  F is sampled
at 16 points in every ring interval above 4 pi d (high precision, because the terms of S cancel),
every change of sign is refined by bisection.  The zeros below 4 pi d are counted from the stored list
of experiment 26, and the part between 1.0 and 1.2 x 4 pi d is used as a check of the root finder.
"""
import glob
import json
import math
import sys
from pathlib import Path

import mpmath as mp
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RUNS = ROOT / "results" / "exp26" / "runs"
OUT = ROOT / "results" / "exp29"
INDEX = {"zeta": 4, "chi3": 1, "chi4": 1, "chi7": 1, "chi5": 0, "chi8": 0}


def lead(x):
    w = np.arccosh(x)
    return np.exp(-w) - np.cosh(w) * np.log1p(np.exp(-2.0 * w))


def zeros_above(d, xmax):
    """Zeros of F between 4 pi d and xmax * 4 pi d, from the stored vector."""
    L = mp.mpf(d["L"])
    xi = [mp.mpf(v) for v in d["xi"]]
    N = len(xi) - 1
    step = 2 * mp.pi / L
    tj2 = [(step * j) ** 2 for j in range(N + 1)]
    half = L / 2

    def F(t):
        s = xi[0] / t
        t2 = t * t
        try:
            for j in range(1, N + 1):
                s += xi[j] * 2 * t / (t2 - tj2[j])
        except ZeroDivisionError:                     # exactly on a ring point: F is smooth there, step aside a little
            return F(t * (1 + mp.mpf(10) ** (-40)))
        return mp.sin(t * half) * s

    T = 4 * mp.pi * mp.mpf(d["d"])
    j0 = int(mp.floor(T / step))
    j1 = min(N - 1, int(mp.floor(xmax * T / step)))
    pts = 16
    zs = []
    prev_t = None
    prev_f = None
    for j in range(j0, j1 + 1):
        for i in range(pts):
            t = step * (j + (i + mp.mpf(1) / 2) / pts)       # never exactly on a ring point
            f = F(t)
            if prev_f is not None and (f > 0) != (prev_f > 0):
                lo, hi, flo = prev_t, t, prev_f
                for _ in range(48):
                    mid = (lo + hi) / 2
                    fm = F(mid)
                    if (fm > 0) == (flo > 0):
                        lo, flo = mid, fm
                    else:
                        hi = mid
                zs.append((lo + hi) / 2)
            prev_t, prev_f = t, f
    return [float(z) for z in zs if z > T], float(T), float(L), N


def main():
    files = sorted(g for g in glob.glob(str(RUNS / "*.json")) if "/eps_" not in g and "/odd_" not in g)
    only = sys.argv[1:]          # optional: names of families
    grid = (1.05, 1.15, 1.3, 1.6, 2.0, 2.6)
    out = {"formula": "m = 2d I(x) - (2n+1)/(4 pi) arcsin(1/x) + r0", "runs": {}}
    seen = set()
    rows = {}
    print("remainder  m - 2 d I(x)  in windows around x")
    print("%-30s n  %s   levels  check" % ("run", " ".join("%6.2f" % g for g in grid)))
    for f in files:
        d = json.loads(Path(f).read_text())
        spec = d["spec"]
        key = (spec, d["d"], d["N"])
        if key in seen or (only and spec not in only):
            continue
        seen.add(key)
        dd = float(d["d"])
        bits = int(d["prec_bits"])
        mp.mp.prec = max(bits, 400)
        N = int(d["N"])
        L = float(d["L"])
        T = 4 * math.pi * dd
        top = 2 * math.pi * N / L
        xmax = min(0.9 * top / T, 4.0)
        if xmax < 1.25:
            continue
        zs, T, L, N = zeros_above(d, xmax)
        stored = np.array([float(v) for v in d["zeros_of_S_below_1.2x4pid"]])
        stored = stored[stored > 0]
        below = int((stored <= T).sum())
        mine = np.array(zs)
        overlap_stored = stored[(stored > T) & (stored < 1.19 * T)]
        overlap_mine = mine[mine < 1.19 * T]
        check = "ok" if len(overlap_stored) == len(overlap_mine) and (len(overlap_mine) == 0 or np.max(np.abs(overlap_stored - overlap_mine)) < 1e-8) else \
                "MISMATCH %d against %d" % (len(overlap_mine), len(overlap_stored))
        k = below + np.arange(1, len(mine) + 1)
        m = mine * L / (2 * math.pi) - k
        x = mine / T
        rem = m - 2 * dd * lead(x)
        row = []
        for g in grid:
            sel = np.abs(x - g) < 0.07 * g + 0.02
            row.append(float(rem[sel].mean()) if sel.sum() >= 3 else None)
        n = INDEX[spec]
        name = Path(f).stem
        print("%-30s %d  %s   %4d    %s" % (name, n, " ".join("%6.2f" % v if v is not None else "   -  " for v in row), len(mine), check), flush=True)
        co = (2 * n + 1) / (4 * math.pi)
        fit = None
        sel = x > 1.12
        if sel.sum() >= 30:
            A = np.vstack([np.ones(sel.sum()), -np.arcsin(1 / x[sel])]).T
            c2, *_ = np.linalg.lstsq(A, rem[sel], rcond=None)
            res = rem[sel] - A @ c2
            cov = np.linalg.inv(A.T @ A) * res.var() * 3.0
            fit = {"r0": float(c2[0]), "a": float(c2[1]), "a_err": float(math.sqrt(cov[1, 1])), "r0_err": float(math.sqrt(cov[0, 0])), "rms_left": float(res.std())}
        out["runs"][name] = {"family": spec, "index": n, "d": dd, "N": N, "levels": len(mine), "x_max": float(x.max()) if len(x) else None,
                             "zeros_below_join": below, "root_finder_check": check, "window_means": dict(zip(["%g" % g for g in grid], row)),
                             "predicted_coefficient": co, "fit": fit,
                             "rms_misfit_r0_eighth": float(np.sqrt(np.mean((rem - (0.125 - co * np.arcsin(1 / x))) ** 2))) if len(x) else None}
        rows.setdefault(n, []).append((name, row, fit))
    print()
    for n in sorted(rows):
        a = np.array([[v if v is not None else np.nan for v in r[1]] for r in rows[n]], dtype=float)
        co = (2 * n + 1) / (4 * math.pi)
        print("index n = %d (%d runs): mean remainder  %s" % (n, len(a), " ".join("%6.2f" % v for v in np.nanmean(a, axis=0))))
        print("                     formula, r0 = 1/8 %s   (coefficient %.3f)" % (" ".join("%6.2f" % (0.125 - co * math.asin(1 / g)) for g in grid), co))
        fits = [r[2] for r in rows[n] if r[2]]
        if fits:
            print("                     fitted coefficient: %s ; fitted r0: %s"
                  % (", ".join("%.2f+-%.2f" % (f["a"], f["a_err"]) for f in fits), ", ".join("%+.2f" % f["r0"] for f in fits)))
    (OUT / "above_join_characters.json").write_text(json.dumps(out, indent=1))
    print("\nwrote results/exp29/above_join_characters.json")


if __name__ == "__main__":
    main()
