"""Experiment 13: does the variance of the count deficit R depend on the range of random seeds?

    PYTHONPATH=src .venv/bin/python experiments/exp13_seed_check.py > results/exp13/seed_check.log

Reason: two sets of GUE samples (seeds 1-400 and seeds 5001-5240, 2000 levels each) gave Var R / formula =
1.012 +- 0.0045 and 0.985 +- 0.004 at u = 3, a difference of four quoted standard errors. Here eight ranges of
400 seeds each are analysed with identical code (GUE, 2000 levels, band rule, u = 1 and u = 3).
Each output line: first seed, Var R (Monte Carlo) / Var R (formula) for u = 1 and u = 3, and the standard error
over the 400 samples. The combination of the eight lines is printed by exp13_summary.py.

The saved log was produced by this code run from a scratch copy (same text, 4 processes, one thread each).
"""
import os

os.environ["NUMBA_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["VECLIB_MAXIMUM_THREADS"] = "1"
from multiprocessing import get_context

import numpy as np

from zv import rmt_curve as rc
from zv import surrogate

us = [1.0, 3.0]


def one(seed):
    x = surrogate.gue_unfolded(2000, seed)
    x = x - x[0] + 0.5
    L = float(x[-1] + 0.5)
    M = int(np.floor(3 * L)) + 2
    W = rc.mode_weights_sharp(us, L, M, "band")
    o = rc.analyse_sample(x, L, W, periodic=False)
    return (o["R"] ** 2).mean(axis=1)


if __name__ == "__main__":
    V = rc.var_R_sharp(us)
    with get_context("spawn").Pool(4) as pool:
        for lo in [1, 401, 801, 1201, 5001, 5401, 10001, 20001]:
            v = np.array(pool.map(one, range(lo, lo + 400), chunksize=10))
            print(lo, "VarR/V", np.round(v.mean(axis=0) / V, 4), "+-", np.round(v.std(axis=0, ddof=1) / np.sqrt(len(v)) / V, 4), flush=True)
