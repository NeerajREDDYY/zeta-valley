"""Experiment 14, step 2b: every off-line zero followed continuously in theta.

F_theta(s) = cos(theta) L(s, chi_R) + sin(theta) g(s) has the zeros of f_t, t = tan(theta).
On the line the zeros are the solutions of rho(u) = tan(theta), rho = -Z_R/Z_g
(exp14_scan.py).  At a local maximum of rho (value rho_c) two zeros on the line merge when
tan(theta) passes rho_c from below and leave the line as a quadruple; the quadruple lives for
increasing theta (through theta = pi/2, the pure fake g, and on to negative t = tan(theta)) until
it comes back to the line at a local minimum of rho.

For every local maximum of rho below height --umax this script follows the zero with
Re s > 1/2 by continuation in theta (secant predictor, Newton corrector, 96-bit ball
arithmetic midpoints; numerical, not certified) and stores the path (theta, beta, gamma).

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_track.py --q 7 --k 1 --umax 1300

Output: results/exp14/tracks_q{q}_k{k}.json
"""
from __future__ import annotations

import argparse
import json
import math
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7
PREC = 96


class Fam:
    def __init__(self, q, k):
        self.q = q
        self.base = cf.family_base(q, k)

    def F(self, theta, s):
        hz = cf.hurwitz_row(self.q, s)
        b = self.base
        LR = sum((hz[r] * b["chi_real"][r] for r in range(self.q - 1)), acb(0))
        Lg = sum((hz[r] * b["b"][r] for r in range(self.q - 1)), acb(0))
        return math.cos(theta) * LR + math.sin(theta) * Lg

    def newton(self, theta, s0, maxit=30):
        s = acb(s0.real, s0.imag)
        h = arb(2) ** (-30)
        for it in range(maxit):
            f0 = self.F(theta, s)
            d = (self.F(theta, s + h) - self.F(theta, s - h)) / (2 * h)
            if not d.is_finite() or d.contains(0):
                return None, it
            step = f0 / d
            s = s - step
            s = acb(s.real.mid(), s.imag.mid())
            if not (abs(float(s.real.mid())) < 6):
                return None, it
            if abs(step).abs_upper() < 1e-20:
                return complex(float(s.real.mid()), float(s.imag.mid())), it + 1
        return None, maxit


def track(args):
    q, k, u_c, rho_c, hmax = args
    t0 = time.time()
    with ccm.working_precision(PREC):
        fam = Fam(q, k)
        theta_c = math.atan(rho_c)
        # get onto the branch just after the birth
        s = None
        for eps0 in (1e-5, 1e-4, 1e-6, 1e-3):
            th = theta_c + eps0
            cands = []
            for d in (1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.2):
                z, _ = fam.newton(th, acb(0.5 + d, u_c))
                if z is not None and z.real - 0.5 > 1e-7 and abs(z.imag - u_c) < 0.3:
                    cands.append(z)
            if cands:
                s = min(cands, key=lambda z: abs(z.imag - u_c) + abs(z.real - 0.5))
                break
        if s is None:
            return {"u_birth": u_c, "rho_birth": rho_c, "theta_birth": theta_c, "failed": True}
        path = [(th, s.real, s.imag)]
        h = eps0
        s_prev, th_prev = None, None
        end = "max turn"
        while th - theta_c < math.pi + 0.01:
            th_new = th + h
            if s_prev is None:
                pred = s
            else:
                pred = s + (s - s_prev) * (h / (th - th_prev))
            if pred.real < 0.5 + 1e-9:
                pred = complex(0.5 + 0.3 * (s.real - 0.5), pred.imag)
            z, its = fam.newton(th_new, acb(pred.real, pred.imag))
            ok = (z is not None and z.real - 0.5 > 1e-8
                  and abs(z - pred) < 0.02 + 0.5 * abs(pred - s) + 5 * (s.real - 0.5) * 0.0)
            if not ok:
                h /= 2
                if h < 1e-9:
                    end = "landed" if s.real - 0.5 < 0.02 else "lost"
                    break
                continue
            s_prev, th_prev = s, th
            s, th = z, th_new
            path.append((th, s.real, s.imag))
            if its <= 4:
                h = min(h * 1.5, hmax)
        # thin the path
        keep = path if len(path) <= 600 else path[::max(1, len(path) // 600)] + [path[-1]]
        return {"u_birth": u_c, "rho_birth": rho_c, "theta_birth": theta_c,
                "theta_end": path[-1][0], "u_end": path[-1][2], "beta_end": path[-1][1],
                "end": end, "n_steps": len(path), "max_delta": max(p[1] for p in path) - 0.5,
                "path": keep, "seconds": round(time.time() - t0, 1), "failed": False}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--umax", type=float, default=1300.0)
    ap.add_argument("--hmax", type=float, default=0.004)
    args = ap.parse_args()
    q, k = args.q, args.k
    crit = json.loads((OUT / ("critical_q%d_k%d.json" % (q, k))).read_text())["critical"]
    ev = [(q, k, c["u"], c["rho"], args.hmax) for c in crit
          if c["kind"] == "max" and c["u"] <= args.umax and c["rho"] is not None]
    print("maxima of rho to follow:", len(ev), flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        tracks = list(ex.map(track, ev, chunksize=4))
    nf = sum(1 for t in tracks if t["failed"])
    ends = {}
    for t in tracks:
        if not t["failed"]:
            ends[t["end"]] = ends.get(t["end"], 0) + 1
    out = {"q": q, "k": k, "umax": args.umax, "n_tracks": len(tracks), "n_failed_start": nf,
           "ends": ends, "tracks": tracks, "seconds": round(time.time() - t0, 1)}
    (OUT / ("tracks_q%d_k%d.json" % (q, k))).write_text(json.dumps(out))
    print("tracks %d, failed starts %d, ends %r, %.0f s" % (len(tracks), nf, ends, time.time() - t0))


if __name__ == "__main__":
    main()
