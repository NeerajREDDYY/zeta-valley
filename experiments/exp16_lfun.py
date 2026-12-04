"""Experiment 16, step 7: the Dirichlet L-function data of experiment 6e with error bars.

    PYTHONPATH=src:experiments NUMBA_NUM_THREADS=4 .venv/bin/python experiments/exp16_lfun.py

Experiment 6e stored only binned rms values. Here the estimates are recomputed for every zero and
every cut-off (same zeros, same cut-offs, same bins of u), and each bin gets
    a block-bootstrap standard error (blocks of 25 consecutive zeros; a zero enters a bin with all
    its cut-offs, so the correlation between cut-offs is kept),
    the random-matrix prediction averaged over the same (zero, cut-off) pairs (fine curve of rmt.json).
Two small differences from experiment 6e: the crossing is interpolated with a cubic instead of a
straight line, and u is computed from the geometric mean of the last term present in the sum and
the first term left out (prime powers n with chi(n) != 0) instead of from the nominal X.

Output: results/exp16/lfunctions.json
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS
from zv import primesum as ps
from zv import zeros as zz

import exp16_common as c
from exp16_collapse import rmt_curve
from exp6e_other_lfunctions import CUTS, FAMILIES, SKIP, U_EDGES, theta


def main():
    curve = rmt_curve()
    res = {"families": {}}
    for name, spec in FAMILIES.items():
        q, a, values, pole = spec["q"], spec["a"], spec["values"], spec["pole"]
        if name == "zeta":
            zero = zz.load_zeros(600)
            zero = zero[zero < 790.3137]
        else:
            zero = np.array(json.loads((RESULTS / "exp4" / "zeros" / f"{name}.json").read_text())["online"])
        index = np.arange(1, len(zero) + 1)
        gap = 2 * np.pi / np.log(q * zero / (2 * np.pi))
        dt = gap.min() / 32
        t0 = zero[SKIP] - 3.0
        npts = int(np.ceil((zero[-1] + 3.0 - t0) / dt)) + 1
        S = c.PrimeSums(t0, dt, npts, [float(X) for X in CUTS], chi=None if name == "zeta" else values)
        smooth = theta(S.t, q, a) / np.pi + pole
        n_all = ps.prime_power_terms(max(CUTS) + 1000)[0]
        if name != "zeta":
            n_all = n_all[np.asarray(values)[(n_all - 1) % len(values)] != 0]
        zs, ks, gs = zero[SKIP:], index[SKIP:], gap[SKIP:]
        logq = np.log(q * zs / (2 * np.pi))
        E, U = [], []
        for X in CUTS:
            below = n_all[n_all <= X]
            if len(below) == 0:
                continue
            pos, num = c.crossings(np.ascontiguousarray(smooth + S.sharp(X)), float(S.t[0]), float(S.t[-1] - S.t[0]) / (npts - 1),
                                   zs, 1.5 * gs, ks.astype(float) - 0.5)
            E.append((pos - zs) / gs)
            U.append(0.5 * np.log(float(below.max()) * float(n_all[n_all > X].min())) / logq)
        E, U = np.array(E), np.array(U)
        C2 = curve(U) ** 2
        rows = []
        for lo, hi in zip(U_EDGES[:-1], U_EDGES[1:]):
            m = (U >= lo) & (U < hi)
            if m.sum() < 150:
                continue

            def stat(ix):
                mm = m[:, ix]
                e, c2, u = E[:, ix][mm], C2[:, ix][mm], U[:, ix][mm]
                if len(u) == 0:
                    return [np.nan] * 5
                pred = np.sqrt(np.mean(c2))
                return [c.rms(e), pred, c.rms(e) / pred, c.med(e), np.exp(np.mean(np.log(u)))]

            v, se = c.boot_stat(stat, E.shape[1])
            rows.append({"u_lo": float(lo), "u_hi": float(hi), "u": v[4], "pairs": int(m.sum()), "zeros_involved": int(m.any(axis=0).sum()),
                         "rms": v[0], "rms_se": se[0], "rmt": v[1], "ratio": v[2], "ratio_se": se[2], "median": v[3],
                         "no_crossing": int(np.isnan(E[m]).sum())})
        res["families"][name] = {"q": q, "zeros_used": int(len(zs)), "height_range": [float(zs[0]), float(zs[-1])], "bins": rows}
        print(f"\n{name}: {len(zs)} zeros, heights {zs[0]:.0f} to {zs[-1]:.0f}")
        print("    u bin        <u>   pairs zeros   rms     +-      RMT     ratio  +-")
        for r in rows:
            print(f"  {r['u_lo']:4.2f}-{r['u_hi']:4.2f}  {r['u']:5.2f}  {r['pairs']:5d} {r['zeros_involved']:4d}  {r['rms']:.5f} {r['rms_se']:.5f} {r['rmt']:.5f}  {r['ratio']:.3f} {r['ratio_se']:.3f}")
    # are the ratios compatible with 1?  chi-square over the bins with 0.6 <= u <= 2.6
    for name, f in res["families"].items():
        sel = [r for r in f["bins"] if 0.6 <= r["u_lo"] and r["u_hi"] <= 2.6]
        z = np.array([(r["ratio"] - 1) / r["ratio_se"] for r in sel])
        w = np.array([1 / r["ratio_se"] ** 2 for r in sel])
        f["summary_0.6_to_2.6"] = {"bins": len(sel), "weighted_mean_ratio": float(np.sum(w * np.array([r["ratio"] for r in sel])) / w.sum()),
                                   "min_ratio": min(r["ratio"] for r in sel), "max_ratio": max(r["ratio"] for r in sel),
                                   "largest_deviation_in_standard_errors": float(np.abs(z).max()), "chi_square": float((z**2).sum())}
        print(name, f["summary_0.6_to_2.6"])
    (c.OUT / "lfunctions.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
