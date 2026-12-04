"""Experiment 15, step 2: estimate the zeros from primes only, for every cut-off.

    PYTHONPATH=src .venv/bin/python experiments/exp15_primetest.py [--xmax 1e7] NAME [NAME ...]
    PYTHONPATH=src .venv/bin/python experiments/exp15_primetest.py --xmax 1e8 --trange 1000 2500 --out chi3_x1e8 chi3
    (second form: only the zeros with height in the range, saved under another name)
    PYTHONPATH=src .venv/bin/python experiments/exp15_primetest.py --xmax 1e7 --family q1000
    (third form: every member of a family of exp15_zeros_family.py)

NAME is "zeta" (zeros 1-100000 from data/, via python-flint) or the name of a zero list made by
exp15_zeros.py / exp15_zeros_afe.py (results/exp15/zeros/NAME.npz).
For every zero gamma_n and every cut-off X the equation

    theta_chi(t)/pi (+1 for zeta) + (1/pi) sum_{p^m <= X} Im(chi(p^m) p^(-i m t)) / (m p^(m/2)) = n - 1/2

is solved near gamma_n (grid step 0.02, the middle upward crossing within 1.5 mean gaps, cubic
interpolation). Saved: the error in units of the local mean gap, and u = ln X / (2 pi density),
with X the largest prime power really used.

Output: results/exp15/pred/NAME.npz
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, lfun
from zv import zeros as zz

OUT = RESULTS / "exp15"


def nominal_cuts(xmax):
    small = [2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32]
    geo = np.unique(np.round(np.exp(np.arange(np.log(40.0), np.log(xmax), np.log(1.3)))).astype(np.int64))
    return np.unique(np.concatenate([small, geo, [int(xmax)]]))


def run(name, xmax, trange=None, out=None):
    path = OUT / "pred" / f"{out or name}.npz"
    if path.exists():
        print(f"{name}: prediction file exists, skipped")
        return
    t0 = time.time()
    if name == "zeta":
        obj = lfun.DirichletL(1, 1, name="zeta")
        zero = zz.load_zeros_float(100000)
        index = np.arange(1, len(zero) + 1)
    else:
        info = json.loads((OUT / "zeros" / f"{name}.json").read_text())
        obj = lfun.DirichletL(info["q"], info["l"], name=name)
        d = np.load(OUT / "zeros" / f"{name}.npz")
        zero, index = d["zeros"], d["index"]
    if trange is not None:
        keep = (zero >= trange[0]) & (zero <= trange[1])
        zero, index = zero[keep], index[keep]
    n, omega, A, B = obj.prime_terms(int(xmax))
    offset = float(np.mean(obj.smooth(zero) - (index - 0.5)))
    r = lfun.prime_test(zero, index, obj.smooth, obj.density, n, omega, A, B, nominal_cuts(xmax),
                        log=lambda s: print(s, flush=True) if len(zero) > 20000 else None)
    np.savez(path, zero=zero, index=index, q=obj.q, **r)
    print(f"{out or name}: q = {obj.q}, {len(zero)} zeros, heights {zero[0]:.2f} to {zero[-1]:.2f}, {len(n)} prime powers up to {int(xmax)}, "
          f"{r['err'].shape[1]} cut-offs; mean offset of the smooth count {offset:+.5f}; error without primes "
          f"{np.sqrt(np.nanmean(r['baseline'] ** 2)):.3f} gaps; {time.time() - t0:.0f} s", flush=True)


def main():
    args = sys.argv[1:]
    xmax, trange, out = 1e7, None, None
    while args and args[0].startswith("--"):
        if args[0] == "--xmax":
            xmax = float(args[1])
            args = args[2:]
        elif args[0] == "--trange":
            trange = (float(args[1]), float(args[2]))
            args = args[3:]
        elif args[0] == "--out":
            out = args[1]
            args = args[2:]
        elif args[0] == "--family":  # all members of a family made by exp15_zeros_family.py
            fam = args[1]
            args = args[2:]
            for f in sorted((OUT / "zeros").glob("q*.json")):
                info = json.loads(f.read_text())
                if info.get("family") == fam:
                    args.append(info["name"])
    (OUT / "pred").mkdir(parents=True, exist_ok=True)
    for name in args:
        run(name, xmax, trange, out)


if __name__ == "__main__":
    main()
