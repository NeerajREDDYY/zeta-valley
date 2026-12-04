"""Experiment 16, step 2: direct random-matrix predictions at the exact cut-offs (no interpolation).

    PYTHONPATH=src:experiments .venv/bin/python experiments/exp16_rmt.py [samples] [processes]

For every cut (shape a, highest frequency u) needed by the comparisons with zeta zeros, the
band-limit recipe (exp16_common.recipe_errors) is applied to independent samples of 2000 unfolded GUE
levels (zv.surrogate.gue_unfolded: the central 2000 eigenvalues of a 6000 x 6000 matrix, unfolded
with the semicircle law; seeds 5001, 5002, ...). The sample is treated as periodic and the outer 15%
at each end are dropped (1400 levels per sample are used). For every cut the script stores the rms
error, the median of |error| and their standard errors (from the scatter between samples).

Cuts:
    sharp   a fine grid u = 0.10, 0.15, ..., 3.20; u = 3.5 to 16 (check of the large-u limit);
            the exact u of every (window, cut-off) of the windows from zero 10^4 upward
            (u from the geometric mean of the largest prime power <= X and the next one)
    family  flat-then-linear weights a = 7/8 ... 0 at the exact u_max of the new windows
    Gonek   a = 1/2 at the exact u_max of the stored Gonek runs

Output: results/exp16/rmt.json
"""

from __future__ import annotations

import os

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("VECLIB_MAXIMUM_THREADS", "1")
os.environ["NUMBA_NUM_THREADS"] = "1"

import json
import sys
import time
from multiprocessing import get_context

import numpy as np

from zv import surrogate

import exp16_common as c

FINE_U = [round(0.10 + 0.05 * i, 2) for i in range(63)]
LARGE_U = [3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 12.0, 16.0]
NEW_X = {"1e6": [1e4, 1e6, 1e8], "1e10": [1e4, 1e6, 1e7, 1e8]}


def cases():
    """Dict key -> (a, u). Keys: 'a|u' with u to 5 decimals."""
    out = {}

    def add(a, u):
        out[f"{a:g}|{c.ukey(u)}"] = (float(a), float(u))

    for u in FINE_U + LARGE_U:
        add(1, u)
    for label in c.HIGH:
        s = c.window_inv_log(label)
        for X in c.CUTS:
            add(1, np.log(c.effective_cut(X)) * s)
        for X in c.CUTS_GONEK:
            add(0.5, 2 * np.log(X) * s)
    for label, Xs in NEW_X.items():
        s = c.window_inv_log(label, new=True)
        for X in Xs:
            for k in range(1, 9):
                add(1, np.log(c.effective_cut(round(X ** (k / 8), 9))) * s)
            for a in c.A_GRID[1:]:
                add(a, np.log(X) * s)
    return out


CASES = None


def work(seed):
    global CASES
    if CASES is None:
        CASES = cases()
    x = surrogate.gue_unfolded(2000, seed)
    cuts = list(CASES.values())
    err, num = c.recipe_errors(x, cuts)
    lo, hi = int(c.EDGE * len(x)), int((1 - c.EDGE) * len(x))
    e, n = err[:, lo:hi], num[:, lo:hi]
    ok = np.isfinite(e)
    e0 = np.where(ok, e, 0.0)
    return np.stack([ok.sum(axis=1), (e0**2).sum(axis=1), np.nanmedian(np.abs(e), axis=1), (n > 1).sum(axis=1),
                     (~ok).sum(axis=1), np.nanmax(np.abs(e), axis=1), e0.sum(axis=1)], axis=1)


def main():
    samples = int(sys.argv[1]) if len(sys.argv) > 1 else 240
    procs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    cs = cases()
    print(f"{len(cs)} cuts, {samples} samples", flush=True)
    t0 = time.time()
    res = []
    with get_context("spawn").Pool(procs) as pool:
        for k, r in enumerate(pool.imap(work, range(5001, 5001 + samples)), 1):
            res.append(r)
            if k % 20 == 0:
                print(f"{k}/{samples} samples, {time.time() - t0:.0f} s", flush=True)
    st = np.array(res)  # samples, cuts, 7
    np.save(c.OUT / "rmt_samples.npy", st)
    tot = st.sum(axis=0)
    loo = tot[None] - st
    ns = st.shape[0]
    rms = np.sqrt(tot[:, 1] / tot[:, 0])
    rms_loo = np.sqrt(loo[:, :, 1] / loo[:, :, 0])
    rms_se = np.sqrt((ns - 1) / ns * ((rms_loo - rms_loo.mean(axis=0)) ** 2).sum(axis=0))
    med = st[:, :, 2].mean(axis=0)
    med_se = st[:, :, 2].std(axis=0, ddof=1) / np.sqrt(ns)
    out = {"samples": ns, "levels_per_sample": int(st[0, 0, 0] + st[0, 0, 4]), "seeds": [5001, 5000 + ns], "cuts": {}}
    for i, (key, (a, u)) in enumerate(cs.items()):
        out["cuts"][key] = {"a": a, "u": u, "rms": float(rms[i]), "rms_se": float(rms_se[i]), "median": float(med[i]),
                            "median_se": float(med_se[i]), "several_crossings": int(tot[i, 3]), "no_crossing": int(tot[i, 4]),
                            "levels": int(tot[i, 0]), "largest": float(st[:, i, 5].max()), "mean": float(tot[i, 6] / tot[i, 0])}
    (c.OUT / "rmt.json").write_text(json.dumps(out, indent=1))
    print("   u      rms      +-      median   rms*u^2   limit 0.04594   several  none")
    for u in [0.5, 1.0, 1.5, 2.0, 3.0] + LARGE_U:
        r = out["cuts"][f"1|{c.ukey(u)}"]
        print(f"  {u:5.2f}  {r['rms']:.5f} {r['rms_se']:.5f}  {r['median']:.5f}  {r['rms'] * u * u:.5f}  "
              f"{r['rms'] * u * u / (1 / (4 * np.sqrt(3) * np.pi)):.4f}  {r['several_crossings']:6d} {r['no_crossing']:5d}")
    print(f"done, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
