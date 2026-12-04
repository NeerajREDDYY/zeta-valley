"""Experiment 15, reference curve: the random-matrix prediction of experiment 6c on a finer grid.

Same recipe as experiments/exp6c_universal_curve.py (band-limited staircase of unfolded GUE levels,
2000 levels per sample, central 70% used), but 48 samples instead of 12 and 64 values of u instead
of 19, so that the curve can be used at the 1% level without interpolation error.
Seeds 1-12 are the samples of experiment 6c: the old curve must be reproduced from them.

    PYTHONPATH=src .venv/bin/python experiments/exp15_gue_curve.py

Output: results/exp15/gue_curve.json
"""

from __future__ import annotations

import json

import numpy as np

from zv import RESULTS, lfun, surrogate

OUT = RESULTS / "exp15"
SAMPLES = 48


def main():
    old = json.loads((RESULTS / "exp6" / "universal_curve.json").read_text())
    u_old = np.array(old["u"])
    u_new = np.exp(np.linspace(np.log(0.05), np.log(3.3), 56))
    u_all = np.unique(np.round(np.concatenate([u_old, u_new]), 5))
    per_seed = []
    for seed in range(1, SAMPLES + 1):
        x = surrogate.gue_unfolded(2000, seed)
        per_seed.append(lfun.staircase_errors(x, u_all))
        if seed % 6 == 0:
            print(f"sample {seed}/{SAMPLES}", flush=True)
    per_seed = np.array(per_seed)
    rms = np.sqrt(np.mean(per_seed**2, axis=0))
    sem = per_seed.std(axis=0, ddof=1) / np.sqrt(SAMPLES)
    rms12 = np.sqrt(np.mean(per_seed[:12] ** 2, axis=0))
    pos = np.searchsorted(u_all, np.round(u_old, 5))
    check = [{"u": float(u), "exp6c": float(e), "same_12_samples_here": float(rms12[p]), "all_samples": float(rms[p])}
             for u, e, p in zip(u_old, old["random_matrix"]["rms_error"], pos)]
    worst = max(abs(c["same_12_samples_here"] / c["exp6c"] - 1) for c in check)
    worst_all = max(abs(c["all_samples"] / c["exp6c"] - 1) for c in check)
    result = {"samples": SAMPLES, "levels_per_sample": 2000, "u": u_all.tolist(), "rms_error": rms.tolist(),
              "standard_error": sem.tolist(), "relative_standard_error": (sem / rms).tolist(),
              "check_against_exp6c": check, "largest_difference_same_samples": worst,
              "largest_difference_all_samples": worst_all}
    (OUT / "gue_curve.json").write_text(json.dumps(result, indent=1))
    print(f"reproduction of the exp6c curve from the same 12 samples: largest relative difference {worst:.2e}")
    print(f"48 samples against the exp6c curve (12 samples): largest relative difference {worst_all:.3f}")
    print(f"relative standard error of the new curve: {np.min(sem / rms):.4f} to {np.max(sem / rms):.4f}")
    for u, e, s in zip(u_all, rms, sem):
        print(f"   u = {u:.4f}   error {e:.5f} +- {s:.5f}")


if __name__ == "__main__":
    main()
