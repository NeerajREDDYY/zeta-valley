"""Experiment 14, step 2: the true zeros of f_t for a grid of t = tan(theta).

For every t the strip 0 < Im s <= T_t is cut into windows of height 10.  In each window
  1. zeros on the line: sign changes of the Hardy function Z_t on a grid of step 0.02
     (refined by bisection); "near misses" (local extrema of Z_t that do not reach 0) are
     kept as seeds;
  2. the total number of zeros of the completed function in the rectangle
     1 - R <= Re s <= R (R >= 2.2 beyond the zero-free half-plane) by the argument principle
     (zv.ccm_general.count_zeros; numerical);
  3. if the numbers differ: a finer grid around the seeds (close pairs on the line), then
     Newton iteration off the line from the seeds, then from a full grid of starting points,
     until  (on-line) + 2 x (off-line pairs) = total.
The first off-line zeros are then refined to 256 bits (Newton, NOT certified).

    PYTHONPATH=src ./.venv/bin/python experiments/exp14_zeros.py --q 7 --k 1 [--only REGEX]

Cache / output: results/exp14/zeros/fam{q}_{k}_t{key}.json (one file per t),
results/exp14/zeros_summary_q{q}_k{k}.json and .csv.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg
from zv import ccm_family as cf

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp14"
ZEROS = OUT / "zeros"
WORKERS = min(7, int(__import__("os").environ.get("EXP14_WORKERS", "7")))   # never more than 7
WINDOW = 10.0
OFFSET = 0.3137
PREC = 96

# t = tan(theta) -> height T up to which all zeros are located.  Chosen from the scan
# (results/exp14/critical_*.json) so that T is well above the first off-line zero.
GRIDS = {
    (7, 1): {
        "inf": 400, "10": 400, "3": 400, "2": 400, "17/10": 400, "13/10": 400, "1": 400,
        "1/2": 400, "7/20": 400, "8/25": 400, "31/100": 600, "3/10": 600, "1/4": 600,
        "1/5": 1300, "17/100": 1300, "3/20": 1300, "3/25": 1300, "1/10": 1300,
        "1/20": 2000, "3/100": 2000, "1/50": 2000, "17/1000": 3000, "1/100": 3000,
        "0": 3000,
        "-1/1000": 3000, "-1/200": 2000, "-1/100": 2000, "-1/80": 800, "-3/200": 800,
        "-2/125": 800, "-1/50": 800, "-3/100": 400, "-1/20": 400, "-1/10": 400,
        "-19/100": 400, "-21/100": 200, "-3/10": 200, "-43/100": 200, "-9/20": 200,
        "-3/5": 200, "-3": 200, "-10": 200,
    },
}


def rect_right(q, k, t):
    """R with max|a(n)| (zeta(R - 0.1) - 1) < 1 and R >= 2.2."""
    with ccm.working_precision(64):
        vals = cf.family_values(q, k, t)
        amax = max(float(abs(v).abs_upper()) for v in vals)
        R = 2.2
        while amax * float((acb(arb(R - 0.1)).zeta().real - 1).upper()) >= 0.999:
            R += 0.1
    return round(R, 1)


def scan_line(spec, t1, t2, step):
    """Zeros of Z on (t1, t2] (bisection) and near-miss seeds, from a grid."""
    zs, seeds = [], []
    with ccm.working_precision(PREC):
        def z(u):
            return float(cg.hardy_real(spec, u).real.mid())
        n = max(2, int(round((t2 - t1) / step)))
        us = [t1 + (t2 - t1) * i / n for i in range(n + 1)]
        vs = [z(u) for u in us]
        for i in range(1, n + 1):
            a, b, fa, fb = us[i - 1], us[i], vs[i - 1], vs[i]
            if fa == 0.0:
                continue
            if fb == 0.0 or (fa < 0) != (fb < 0):
                for _ in range(48):
                    m = 0.5 * (a + b)
                    fm = z(m)
                    if (fm < 0) == (fa < 0):
                        a, fa = m, fm
                    else:
                        b = m
                zs.append(0.5 * (a + b))
        for i in range(1, n):
            v0, v1, v2 = vs[i - 1], vs[i], vs[i + 1]
            if v1 > 0 and v1 <= v0 and v1 <= v2 or v1 < 0 and v1 >= v0 and v1 >= v2:
                seeds.append((us[i], abs(v1)))
    return zs, seeds


def newton_off(vals, s0, t_lo, t_hi, prec=128):
    with ccm.working_precision(prec):
        h = arb(2) ** (-(prec // 3))
        s = acb(s0.real, s0.imag)
        for _ in range(60):
            f0 = cg.periodic_L(vals, s)
            d = (cg.periodic_L(vals, s + h) - cg.periodic_L(vals, s - h)) / (2 * h)
            if not d.is_finite() or d.contains(0):
                return None
            step = f0 / d
            s = s - step
            s = acb(s.real.mid(), s.imag.mid())
            re_, im_ = float(s.real.mid()), float(s.imag.mid())
            if not (-2.5 < re_ < 3.5 and t_lo - 3 < im_ < t_hi + 3):
                return None
            if abs(step).abs_upper() < 1e-25:
                return re_, im_
    return None


def window(args):
    q, k, t, t1, t2, R = args
    spec = cf.family_spec(q, k, t)
    t0 = time.time()
    online, seeds = scan_line(spec, t1, t2, 0.02)
    count = cg.count_zeros(spec, t1, t2, left=1 - R, right=R)
    total = int(round(count))
    note = ""
    offline = []
    if total != len(online):
        # close pairs on the line near the seeds
        extra = []
        for u, v in seeds:
            zs2, _ = scan_line(spec, max(t1, u - 0.03), min(t2, u + 0.03), 0.0005)
            extra += zs2
        if extra:
            merged = sorted(online + extra)
            ded = []
            for z in merged:
                if not ded or z - ded[-1] > 1e-9:
                    ded.append(z)
            if len(ded) > len(online):
                note += "close pair on the line found with the fine grid; "
                online = ded
    if total != len(online):
        with ccm.working_precision(128):
            vals = spec.values()

        def add(res):
            if res is None:
                return
            re_, im_ = res
            if re_ < 0.5:
                re_ = 1.0 - re_
            if re_ > 0.5 + 1e-7 and t1 < im_ <= t2:
                if not any(abs(re_ - a) < 1e-8 and abs(im_ - b) < 1e-8 for a, b in offline):
                    offline.append((re_, im_))

        for u, v in sorted(seeds, key=lambda sv: sv[1]):
            for d in (0.02, 0.1, 0.25, 0.5, 0.8, 1.2):
                add(newton_off(vals, acb(0.5 + d, u), t1, t2))
            if len(online) + 2 * len(offline) == total:
                break
        if len(online) + 2 * len(offline) != total:
            note += "seeded search incomplete, grid search used; "
            for grid in (0.2, 0.1, 0.05):
                for re_, im_ in cg.offline_zeros(spec, t1, t2, sigma_max=R, grid=grid):
                    add((re_, im_))
                if len(online) + 2 * len(offline) == total:
                    break
    offline.sort(key=lambda z: z[1])
    complete = (len(online) + 2 * len(offline) == total)
    return {"t1": t1, "t2": t2, "online": online, "offline": offline,
            "count_argument_principle": count, "complete": bool(complete), "note": note,
            "seconds": round(time.time() - t0, 1)}


def window_zero(args):
    """The window around height 0: zeros on the real axis and at very low height.
    Counted over -0.3137 < Im s <= 0.3137; zeros of Z at |u| < 0.3137 by sign changes."""
    q, k, t, R = args
    spec = cf.family_spec(q, k, t)
    count = cg.count_zeros(spec, -OFFSET, OFFSET, left=1 - R, right=R)
    online, _ = scan_line(spec, -OFFSET, OFFSET, 0.002)
    return {"count_argument_principle": count, "online": online}


def refine(args):
    q, k, t, re_, im_, bits = args
    spec = cf.family_spec(q, k, t)
    rho, resid, step = cg.refine_offline_zero(spec, re_, im_, bits)
    with ccm.working_precision(bits + 40):
        digits = int(bits * 0.30103) - 2
        return {"re": rho.real.str(digits, radius=False), "im": rho.imag.str(digits, radius=False),
                "abs_f_at_zero_upper": resid, "last_newton_step_upper": step}


def compute(q, k, t, T, ex):
    R = rect_right(q, k, t)
    edges = [OFFSET]
    u = WINDOW + OFFSET
    while u < T + 1e-9:
        edges.append(u)
        u += WINDOW
    t0 = time.time()
    wins = list(ex.map(window, [(q, k, t, a, b, R) for a, b in zip(edges[:-1], edges[1:])]))
    w0 = window_zero((q, k, t, R))
    online = [z for w in wins for z in w["online"]]
    offline = [z for w in wins for z in w["offline"]]
    hp = list(ex.map(refine, [(q, k, t, a, b, 256) for a, b in offline[:6]]))
    return {"q": q, "k": k, "t": t, "theta": cf.theta_of(t), "T": edges[-1],
            "rectangle": [1 - R, R],
            "n_online": len(online), "n_offline_pairs": len(offline),
            "all_windows_complete": all(w["complete"] for w in wins),
            "incomplete_windows": [(w["t1"], w["t2"]) for w in wins if not w["complete"]],
            "window_at_height_0": w0,
            "online": online, "offline": offline, "offline_hp": hp,
            "windows": [{kk: w[kk] for kk in ("t1", "t2", "count_argument_principle", "complete",
                                             "note", "seconds")}
                        | {"n_online": len(w["online"]), "n_offline_pairs": len(w["offline"])}
                        for w in wins],
            "seconds": round(time.time() - t0, 1)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--q", type=int, default=7)
    ap.add_argument("--k", type=int, default=1)
    ap.add_argument("--only", default=None)
    ap.add_argument("--extra", nargs="*", default=[],
                    help="additional t:T pairs, e.g. 1/64:800 or m1/64:800 (m = minus)")
    args = ap.parse_args()
    q, k = args.q, args.k
    grid = dict(GRIDS.get((q, k), {}))
    for item in args.extra:
        tt, TT = item.split(":")
        grid[tt.replace("m", "-")] = float(TT)   # "m1/50" = -1/50 (argparse and minus signs)
    ZEROS.mkdir(parents=True, exist_ok=True)
    rows = []
    with ProcessPoolExecutor(max_workers=WORKERS) as ex:
        for t, T in grid.items():
            path = ZEROS / ("fam%d_%d_t%s.json" % (q, k, cf.tkey(t)))
            if path.exists():
                d = json.loads(path.read_text())
                # the cached run is reused if it covers the windows that T would give
                if d["T"] + WINDOW + 1e-6 < T + OFFSET and not (args.only and not re.search(args.only, t)):
                    d = None
            else:
                d = None
            if d is None:
                if args.only and not re.fullmatch(args.only, t):
                    continue
                d = compute(q, k, t, T, ex)
                path.write_text(json.dumps(d, indent=1))
                print("t=%-8s T=%6.1f on-line %5d off-line pairs %4d complete=%s real-axis count %.3f %6.0f s"
                      % (t, d["T"], d["n_online"], d["n_offline_pairs"], d["all_windows_complete"],
                         d["window_at_height_0"]["count_argument_principle"], d["seconds"]),
                      flush=True)
            rows.append(d)
    summ = []
    for d in rows:
        off = d["offline"]
        hp = d.get("offline_hp", [])
        summ.append({"t": d["t"], "theta": d["theta"], "T": d["T"], "n_online": d["n_online"],
                     "n_offline_pairs": d["n_offline_pairs"],
                     "complete": d["all_windows_complete"],
                     "count_near_height_0": d["window_at_height_0"]["count_argument_principle"],
                     "first_offline": [[float(h["re"][:22]), float(h["im"][:22])] for h in hp],
                     "max_abs_f_at_refined_zero": max([h["abs_f_at_zero_upper"] for h in hp],
                                                      default=None)})
    summ.sort(key=lambda r: (r["theta"] if r["theta"] > 0 else r["theta"] + math.pi))
    (OUT / ("zeros_summary_q%d_k%d.json" % (q, k))).write_text(json.dumps(summ, indent=1))
    with open(OUT / ("zeros_summary_q%d_k%d.csv" % (q, k)), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["t", "theta", "T", "n_online", "n_offline_pairs", "complete",
                    "beta1", "gamma1", "beta2", "gamma2", "beta3", "gamma3"])
        for r in summ:
            fo = r["first_offline"][:3]
            flat = [x for z in fo for x in z] + [""] * (6 - 2 * len(fo))
            w.writerow([r["t"], "%.6f" % r["theta"], r["T"], r["n_online"], r["n_offline_pairs"],
                        r["complete"]] + flat)
    print("written zeros_summary for %d values of t" % len(summ))


if __name__ == "__main__":
    main()
