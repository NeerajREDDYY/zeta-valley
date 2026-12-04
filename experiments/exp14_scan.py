"""Experiment 14, step 1: the two Hardy functions on the critical line.

For the family f_t = (L(s, chi_R) + t g(s))/(1 + t) (see src/zv/ccm_family.py) the Hardy
function is (Z_R(u) + t Z_g(u))/(1 + t), so ONE scan of the pair (Z_R, Z_g) gives the zeros on
the line for every t at once: they are the solutions of rho(u) = t, rho = -Z_R/Z_g.

As t grows, two zeros on the line merge and leave the line at a local maximum of rho (value
0 < rho_max < t) and an off-line pair comes back to the line at a local minimum.  The script
  1. evaluates (Z_R, Z_g) on a grid of step H up to height T (Arb, 96 bits, 7 processes),
  2. finds every critical point of rho (zeros of the Wronskian Z_R' Z_g - Z_R Z_g'), refined
     by bisection with direct evaluations, with its value and type,
  3. writes results/exp14/scan_q{q}_k{k}.npz and critical_q{q}_k{k}.json.

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_scan.py --q 7 --k 1 --T 3000

Numerical (double-precision output of 96-bit ball evaluations); nothing here is a proof.
"""
from __future__ import annotations

import argparse
import json
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from flint import arb

from zv import ccm
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7
PREC = 96


def chunk(args):
    q, k, i0, i1, h = args
    out = np.empty((i1 - i0, 2))
    with ccm.working_precision(PREC):
        base = cf.family_base(q, k)
        for i in range(i0, i1):
            zr, zg = cf.hardy_pair(q, k, arb(i) * arb(h), base)
            out[i - i0, 0] = float(zr.real.mid())
            out[i - i0, 1] = float(zg.real.mid())
    return i0, out


def pair_at(q, k, u, base):
    zr, zg = cf.hardy_pair(q, k, arb(u), base)
    return float(zr.real.mid()), float(zg.real.mid())


def refine_chunk(args):
    """Refine critical points of rho: zero of w(u) = Z_R'(u) Z_g(u) - Z_R(u) Z_g'(u)
    (central differences, step 1e-5) in [ua, ub] by bisection."""
    q, k, brackets = args
    res = []
    with ccm.working_precision(PREC):
        base = cf.family_base(q, k)
        d = 1e-5

        def w(u):
            r0, g0 = pair_at(q, k, u, base)
            r1, g1 = pair_at(q, k, u + d, base)
            r_1, g_1 = pair_at(q, k, u - d, base)
            return (r1 - r_1) * g0 - r0 * (g1 - g_1), r0, g0

        for ua, ub in brackets:
            wa = w(ua)[0]
            for _ in range(40):
                um = 0.5 * (ua + ub)
                wm = w(um)[0]
                if (wm < 0) == (wa < 0):
                    ua, wa = um, wm
                else:
                    ub = um
            um = 0.5 * (ua + ub)
            wm, r0, g0 = w(um)
            wl = w(um - 1e-3)[0]
            wr = w(um + 1e-3)[0]
            # rho' = -w / Z_g^2: rho has a maximum when w goes from - to +
            kind = "max" if (wl < 0 < wr) else ("min" if (wl > 0 > wr) else "?")
            res.append({"u": um, "rho": -r0 / g0 if g0 != 0 else None, "Z_R": r0, "Z_g": g0,
                        "kind": kind})
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--T", type=float, default=3000.0)
    ap.add_argument("--h", type=float, default=0.01)
    args = ap.parse_args()
    q, k, T, h = args.q, args.k, args.T, args.h
    OUT.mkdir(parents=True, exist_ok=True)
    tag = "q%d_k%d" % (q, k)
    npz = OUT / ("scan_%s.npz" % tag)
    t0 = time.time()
    n = int(round(T / h)) + 1
    if npz.exists() and np.load(npz)["Z"].shape[0] >= n:
        Z = np.load(npz)["Z"]
        print("scan cached:", npz, flush=True)
    else:
        size = 2000
        jobs = [(q, k, i0, min(n, i0 + size), h) for i0 in range(0, n, size)]
        Z = np.empty((n, 2))
        with ProcessPoolExecutor(max_workers=WORKERS) as ex:
            for i0, blk in ex.map(chunk, jobs):
                Z[i0:i0 + blk.shape[0]] = blk
        np.savez_compressed(npz, Z=Z, h=h)
        print("scan: %d points to T = %.1f in %.0f s" % (n, T, time.time() - t0), flush=True)
    u = np.arange(Z.shape[0]) * h
    ZR, ZG = Z[:, 0], Z[:, 1]
    # Wronskian on the grid (central differences)
    w = np.zeros_like(ZR)
    w[1:-1] = (ZR[2:] - ZR[:-2]) * ZG[1:-1] - ZR[1:-1] * (ZG[2:] - ZG[:-2])
    idx = np.nonzero((w[1:-2] < 0) != (w[2:-1] < 0))[0] + 1
    brackets = [(float(u[i]), float(u[i + 1])) for i in idx]
    print("critical points of rho (grid):", len(brackets), flush=True)
    parts = [brackets[i::WORKERS * 4] for i in range(WORKERS * 4)]
    crit = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for res in ex.map(refine_chunk, [(q, k, p) for p in parts if p]):
            crit += res
    crit.sort(key=lambda c: c["u"])
    zr_zeros = int(np.count_nonzero((ZR[:-1] < 0) != (ZR[1:] < 0)))
    zg_zeros = int(np.count_nonzero((ZG[:-1] < 0) != (ZG[1:] < 0)))
    out = {"q": q, "k": k, "T": float(u[-1]), "h": h, "prec_bits": PREC,
           "sign_changes_Z_R": zr_zeros, "sign_changes_Z_g": zg_zeros,
           "n_critical": len(crit), "critical": crit,
           "seconds": round(time.time() - t0, 1)}
    (OUT / ("critical_%s.json" % tag)).write_text(json.dumps(out, indent=1))
    print("sign changes: Z_R %d, Z_g %d; critical points %d; %.0f s"
          % (zr_zeros, zg_zeros, len(crit), time.time() - t0), flush=True)


if __name__ == "__main__":
    main()
