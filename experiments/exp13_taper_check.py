"""Experiment 13: independent checks of the general-weight variance formula for tapered weights.

    PYTHONPATH=src .venv/bin/python experiments/exp13_taper_check.py > results/exp13/taper_check.log

(a) Finite-N circular ensemble, mode weights w(m/N): the exact Fourier sums (zv.rmt_curve.var_R_cue_fourier)
    against a brute-force real-space quadrature of
        Var = int h^2 (1 - S_N^2) - int int h(x) h(y) (S_N(x-y) - S_N(x) S_N(y))^2
    (midpoint rule, two grids and Richardson extrapolation in the grid step).
(b) The Fourier sums for growing N against the infinite-N formula (PLWeight.var_R, Gauss-Legendre quadrature).
"""
import json

import numpy as np

from zv import RESULTS
from zv import rmt_curve as rc

OUT = RESULTS / "exp13"


def realspace(N, wm, per_gap):
    n = N * per_gap
    x = (np.arange(n) + 0.5) / per_gap
    h = 0.5 - x / N
    for m, w in enumerate(wm, 1):
        if w != 0.0:
            h -= w * np.sin(2 * np.pi * m * x / N) / (np.pi * m)

    def SN(d):
        den = N * np.sin(np.pi * d / N)
        small = np.abs(den) < 1e-12
        return np.where(small, 1.0, np.sin(np.pi * d) / np.where(small, 1.0, den))

    s0 = SN(x)
    K = SN(x[:, None] - x[None, :]) - s0[:, None] * s0[None, :]
    return float(np.sum(h**2 * (1 - s0**2)) / per_gap - h @ (K**2) @ h / per_gap**2)


def main():
    bw = json.loads((OUT / "best_weight.json").read_text())
    res = []
    for um in (1.6, 3.0):
        e = bw["by_u_max"][str(um)]
        cands = [("a=0.25", rc.linear_family(0.25, um)), ("a=0", rc.linear_family(0.0, um)),
                 ("optimised, free end", rc.PLWeight(e["knots"], e["weights"]["monotone_jump"]["w_at_knots"])),
                 ("optimised, ends at zero", rc.PLWeight(e["knots"], e["weights"]["monotone_zero"]["w_at_knots"]))]
        for name, wt in cands:
            N = 40
            wm = wt(np.arange(1, int(um * N) + 2) / N)
            f = rc.var_R_cue_fourier(N, None, weights=wm)
            r1, r2 = realspace(N, wm, 30), realspace(N, wm, 60)
            ext = r2 + (r2 - r1) / 3.0
            inf = wt.var_R()
            line = f"u_max={um} {name:24s} N=40: Fourier sums {f:.10f}  real space {r1:.10f} {r2:.10f} extrapolated {ext:.10f}  (difference {f - ext:+.1e})"
            ratios = []
            for N in (200, 800, 3200):
                wm = wt(np.arange(1, int(um * N) + 2) / N)
                ratios.append(rc.var_R_cue_fourier(N, None, weights=wm) / inf)
            line += "   finite N / infinite-N formula: " + "  ".join(f"N={N}: {r:.5f}" for N, r in zip((200, 800, 3200), ratios))
            print(line, flush=True)
            res.append({"u_max": um, "weight": name, "fourier_N40": f, "realspace_N40_extrapolated": ext, "var_R_infinite": inf, "ratio_N200_800_3200": ratios})
    (OUT / "taper_check.json").write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
