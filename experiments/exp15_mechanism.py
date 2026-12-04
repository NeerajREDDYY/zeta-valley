"""Experiment 15, extra reading: the band-limited staircase of the TRUE zeros (no primes), as in F6.10.

    PYTHONPATH=src .venv/bin/python experiments/exp15_mechanism.py

For each data set and each window of L = 2 pi * density, the zeros are cut into runs of 2000
consecutive zeros, unfolded with the exact smooth count, and passed through the recipe of experiment
6c (waves faster than u per gap removed from the staircase; where does it cross n - 1/2?). The rms
error divided by the random-matrix curve at the same u is compared with the ratio measured with real
prime sums (analysis.json). If the two agree, a deviation from the curve is a property of the zeros
themselves (their statistics are not yet those of random matrices), not of the prime sum.

Output: results/exp15/mechanism.json
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS, lfun
from zv import zeros as zz

OUT = RESULTS / "exp15"
U = [0.125, 0.175, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.075, 1.225, 1.4, 1.625, 1.875]
RUN = 2000
L_EDGES = [4.0, 6.0, 7.0, 8.0, 9.0, 10.0]
SETS = ["zeta", "chi3", "chi4", "chi5", "chi5c_a", "chi5c_b", "chi7c_a", "chi7c_b"]


def main():
    g = json.loads((OUT / "reference_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    pred = curve(np.array(U))
    result = {"u": U, "run_length": RUN, "sets": {}}
    for name in SETS:
        if name == "zeta":
            obj = lfun.DirichletL(1, 1)
            zero = zz.load_zeros_float(100000)
        else:
            p = OUT / "zeros" / f"{name}.json"
            if not p.exists():
                continue
            info = json.loads(p.read_text())
            obj = lfun.DirichletL(info["q"], info["l"])
            zero = np.load(OUT / "zeros" / f"{name}.npz")["zeros"]
        L = 2 * np.pi * obj.density(zero)
        x_all = obj.smooth(zero)
        rows = []
        for lo, hi in zip(L_EDGES[:-1], L_EDGES[1:]):
            idx = np.nonzero((L >= lo) & (L < hi) & (np.arange(len(zero)) >= 30))[0]
            nrun = len(idx) // RUN
            if nrun == 0:
                continue
            per = []
            for r in range(nrun):
                x = x_all[idx[r * RUN:(r + 1) * RUN]]
                x = (x - x[0]) * (len(x) - 1) / (x[-1] - x[0])
                per.append(lfun.staircase_errors(x, U))
            per = np.array(per)
            rms = np.sqrt(np.mean(per**2, axis=0))
            se = per.std(axis=0, ddof=1) / np.sqrt(nrun) if nrun > 1 else np.full(len(U), np.nan)
            rows.append({"L_lo": lo, "L_hi": hi, "runs": int(nrun), "ratio": (rms / pred).tolist(), "ratio_err": (se / pred).tolist()})
            print(f"{name}  L {lo:.0f}-{hi:.0f}  ({nrun} runs of {RUN} zeros)  ratio to the random-matrix curve:")
            print("     u     " + " ".join(f"{u:6.3f}" for u in U))
            print("     ratio " + " ".join(f"{v:6.3f}" for v in rms / pred))
            print("     +-    " + " ".join(f"{v:6.3f}" for v in se / pred), flush=True)
        result["sets"][name] = rows
    # like for like: the same zeros, the same cut-offs, prime sum against band-limited staircase
    print("\nSame zeros, same cut-offs: rms error of the prime sum / rms error of the band-limited staircase of the true zeros")
    result["like_for_like"] = {}
    for name in ("chi3", "chi5c_a", "zeta"):
        pp = OUT / "pred" / f"{name}.npz"
        if not pp.exists():
            continue
        d = np.load(pp)
        if name == "zeta":
            obj = lfun.DirichletL(1, 1)
        else:
            info = json.loads((OUT / "zeros" / f"{name}.json").read_text())
            obj = lfun.DirichletL(info["q"], info["l"])
        zero = d["zero"]
        L = 2 * np.pi / d["gap"]
        idx = np.nonzero((L >= 8.0) & (L < 9.0))[0]
        acc = {}
        for r in range(min(7, len(idx) // RUN)):
            sl = idx[r * RUN:(r + 1) * RUN]
            x = obj.smooth(zero[sl])
            x = (x - x[0]) * (len(x) - 1) / (x[-1] - x[0])
            lo, hi = int(lfun.EDGE * RUN), int((1 - lfun.EDGE) * RUN)
            uc = d["u"][sl][lo:hi].mean(axis=0)
            sel = (uc > 0.15) & (uc < 1.9)
            mech = lfun.staircase_errors(x, list(uc[sel]))
            prim = np.sqrt(np.nanmean(d["err"][sl][lo:hi][:, sel] ** 2, axis=0))
            for X, u, m, pr in zip(d["cut_last"][sel], uc[sel], mech, prim):
                acc.setdefault(int(X), []).append((u, m, pr))
        rows = []
        for X, v in acc.items():
            v = np.array(v)
            m, pr = np.sqrt(np.mean(v[:, 1] ** 2)), np.sqrt(np.mean(v[:, 2] ** 2))
            rows.append({"X": X, "u": float(v[:, 0].mean()), "staircase_rms": float(m), "primes_rms": float(pr), "primes_over_staircase": float(pr / m),
                         "staircase_over_curve": float(m / curve(v[:, 0].mean()))})
        result["like_for_like"][name] = rows
        r_all = np.array([r["primes_over_staircase"] for r in rows])
        u_all = np.array([r["u"] for r in rows])
        hi_u = u_all >= 0.5
        print(f"  {name}: {min(7, len(idx) // RUN)} runs of {RUN} zeros with L in 8-9; {len(rows)} cut-offs; primes/staircase for u >= 0.5: "
              f"{r_all[hi_u].min():.3f} to {r_all[hi_u].max():.3f} (mean {r_all[hi_u].mean():.3f}); for u < 0.5: {r_all[~hi_u].min():.3f} to {r_all[~hi_u].max():.3f}")
        for r in rows:
            print(f"      X = {r['X']:8d}  u = {r['u']:.3f}   primes/staircase {r['primes_over_staircase']:.3f}   staircase/curve {r['staircase_over_curve']:.3f}")
    (OUT / "mechanism.json").write_text(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
