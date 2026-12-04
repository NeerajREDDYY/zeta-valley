"""Experiment 15, check of the reference curve with a second random-matrix ensemble.

The curve of experiment 6c uses GUE levels unfolded with the semicircle law. Here the same recipe is
applied to the eigenangles of Haar-random unitary matrices (CUE, N = 1200), which have exactly
constant density and need no unfolding. In the limit of large matrices both have the same local
statistics, so the two curves must agree within their statistical errors.

    PYTHONPATH=src .venv/bin/python experiments/exp15_cue_check.py

Output: results/exp15/cue_check.json
"""

from __future__ import annotations

import json

import numpy as np
from scipy.stats import unitary_group

from zv import RESULTS, lfun

OUT = RESULTS / "exp15"
N, SAMPLES = 1200, 40
U = [0.125, 0.175, 0.25, 0.35, 0.45, 0.55, 0.65, 0.75, 0.85, 0.95, 1.0, 1.075, 1.225, 1.4, 1.625, 1.875, 2.15, 2.45, 2.8]


def main():
    g = json.loads((OUT / "gue_curve.json").read_text())
    curve = lfun.curve_fn(g["u"], g["rms_error"])
    rng = np.random.default_rng(15)
    per = []
    for k in range(SAMPLES):
        m = unitary_group.rvs(N, random_state=rng)
        ang = np.sort(np.angle(np.linalg.eigvals(m)))
        per.append(lfun.staircase_errors(ang * N / (2 * np.pi), U))
        if (k + 1) % 8 == 0:
            print(f"sample {k + 1}/{SAMPLES}", flush=True)
    per = np.array(per)
    rms = np.sqrt(np.mean(per**2, axis=0))
    se = per.std(axis=0, ddof=1) / np.sqrt(SAMPLES)
    pred = curve(np.array(U))
    out = {"N": N, "samples": SAMPLES, "u": U, "cue_rms": rms.tolist(), "cue_standard_error": se.tolist(),
           "gue_curve": pred.tolist(), "ratio_cue_to_gue": (rms / pred).tolist(), "ratio_err": (se / pred).tolist()}
    (OUT / "cue_check.json").write_text(json.dumps(out, indent=1))
    print("   u     CUE      GUE curve   ratio")
    for u, a, b, s in zip(U, rms, pred, se):
        print(f"  {u:5.3f}  {a:.5f}  {b:.5f}   {a / b:.3f} +- {s / b:.3f}")


if __name__ == "__main__":
    main()
