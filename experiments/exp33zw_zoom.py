"""Experiment 33, part 47: a closer look at the last 0.1 below a prime cut-off (step 1/256 instead of 1/64).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zw_zoom.py run chi4 13 200
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zw_zoom.py show chi4 13

Question: the summed law's curvature grows like 1/(distance to the whole number) (a logarithmic singularity of the slope).
A theorem of Chekmachev says the true eigenvalue is differentiable at prime powers.  So the measured curvature must grow
more slowly than the law's close to the prime.  Where does it leave the law, and do two matrix sizes agree there?
Grid: true cut-off c = k + j/256, j = -26..2; plain certified program at 256 bits; one data file per (name, k, N).
Law: single waves, numbers 2 to 5000.  Output: results/exp33/zoom_<name>_<k>.txt
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
H = 256
JS = list(range(-26, 3))


def law(name, c, nmax=5000):
    cond, C, vals, rng = ph.FAM[name]
    n = np.arange(2, nmax + 1)
    ch = np.ones(len(n)) if vals is None else np.array(vals)[(n - 1) % len(vals)]
    n = n[ch != 0]; ch = ch[ch != 0]
    xs = (n + 1 / n) / 2
    W = np.zeros(len(c))
    for i, cc in enumerate(c):
        d = cc / cond
        r0 = np.arctan(math.pi / (2 * np.log(2 * cc * xs))) / (2 * math.pi)
        phase = -C + (C + 0.25) * (2 / math.pi) * np.arcsin(1 / xs) - r0 - 0.125
        A = (math.sqrt(2) / math.pi) / (np.sqrt(d) * xs * (xs * xs - 1) ** 0.25)
        W[i] = np.sum(ch * A * np.cos(2 * np.pi * (d * (n - 1 / n) + phase)) / np.sqrt(n))
    return W


def run(name, k, N):
    import exp30_runs as e30
    from zv import ccm
    from zv import ccm_general as cg
    path = OUT / ("zoom_%s_%d_%d.json" % (name, k, N))
    res = json.load(open(path)) if path.exists() else {}
    q = ph.FAM[name][0]
    for j in JS:
        cq = Fraction(k) + Fraction(j, H)
        key = str(j)
        if key in res:
            continue
        t0 = time.time()
        with ccm.working_precision(256):
            if name == "zeta":
                tab = ccm.tables(cq, N) if hasattr(ccm, "tables") else None
                gs = ccm.ground_state(cq, N) if tab is None else ccm.ground_state(None, N, tab)
            else:
                spec = e30.build_spec(e30.case("F", name, name, float(cq), N, q=q))
                gs = ccm.ground_state(None, N, cg.general_tables(spec, cq, N))
            v = float(gs["even_eigs"][0].log().mid())
        res[key] = {"c": float(cq), "j": j, "N": N, "ln_eps": v, "simple_even": bool(gs["simple_even"]), "seconds": time.time() - t0}
        print("%s c=%s N=%d: done in %.0f s" % (name, cq, N, time.time() - t0), flush=True)
        path.write_text(json.dumps(res, indent=1))


def show(name, k):
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    c = np.array([k + j / H for j in JS])
    w2 = (law(name, c)[2:] - 2 * law(name, c)[1:-1] + law(name, c)[:-2]) * H * H
    pr("%s just below the true cut-off %d: curvature of ln eps in steps of 1/256 (second difference times 256^2), against the single-wave law (numbers 2 to 5000)" % (name, k))
    pr("distance below %d (in 1/256):   %s" % (k, "  ".join("%6d" % (-j) for j in JS[1:-1])))
    pr("law:                           %s" % "  ".join("%+6.1f" % x for x in w2))
    for path in sorted(OUT.glob("zoom_%s_%d_*.json" % (name, k))):
        res = json.load(open(path))
        if len(res) < len(JS):
            pr("%s: only %d of %d" % (path.name, len(res), len(JS)))
            continue
        v = np.array([res[str(j)]["ln_eps"] for j in JS]); N = res["0"]["N"]
        m2 = (v[2:] - 2 * v[1:-1] + v[:-2]) * H * H
        pr("measured, matrix size %4d:     %s" % (N, "  ".join("%+6.1f" % x for x in m2)))
        pr("   measured / law:             %s" % "  ".join("%+6.2f" % (x / y) for x, y in zip(m2, w2)))
    (OUT / ("zoom_%s_%d.txt" % (name, k))).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        run(a[1], int(a[2]), int(a[3]))
    else:
        show(a[1], int(a[2]))
