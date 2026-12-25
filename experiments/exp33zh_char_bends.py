"""Experiment 33, part 33: the bends below whole-number cut-offs in a CHARACTER (chi mod 4), as a blind test of the summed law.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zh_char_bends.py predict chi4 5,6,7
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zh_char_bends.py run chi4 5,6,7 200
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33zh_char_bends.py outcome chi4

For chi mod 4 the summed law (every whole number n, weight chi(n)/sqrt(n), rhythm n - 1/n per unit of d = c/4) comes
into step just below every ODD whole-number value m of the TRUE cut-off c (d = m/4), with the sign chi(m), and not at
all below an even one.  Grid: c = m - 18/64 ... m + 10/64 in steps of 1/64 (d in steps of 1/256), one fixed matrix
size, plain certified program at 256 bits.  Curvature = second difference in c.
States: results/exp33/char_bends.json.  Outputs: char_bends_prediction_<name>.json, char_bends_<name>.txt
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
PATH = OUT / "char_bends.json"
Q = {"chi3": 3, "chi4": 4, "chi5": 5, "chi7": 7}
NMAX = 600


def law_sum(name, d, nmax=NMAX):
    d = np.asarray(d, dtype=float)
    W = np.zeros(len(d))
    for n in range(2, nmax + 1):
        ch = ph.chi(name, n)
        if ch:
            W += ch * wf.term(name, n, d) / math.sqrt(n)
    return W


def grid_c(m):
    return np.array([m + j / 64 for j in range(-18, 11)])


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def predict(name, ms):
    res = {}
    for m in ms:
        c = grid_c(m)
        w2 = d2(law_sum(name, c / Q[name]))
        res[str(m)] = {"c": c.tolist(), "law_d2": w2.tolist()}
        print("%s, c near %d (chi = %+d): curvature of the summed law from m - 12/64 to m + 6/64:  %s" % (name, m, ph.chi(name, m), "  ".join("%+.0f" % x for x in w2[5:24])))
    (OUT / ("char_bends_prediction_%s.json" % name)).write_text(json.dumps(res, indent=1))


def run(name, ms, N, tag="", jlo=-18, jhi=10):
    import exp30_runs as e30
    from zv import ccm
    from zv import ccm_general as cg
    q = Q[name]
    # chi3 and chi4 share the old file; every other name (and every tag) has its own file, so that two processes never write the same file
    PATH = OUT / ("char_bends.json" if name in ("chi3", "chi4") and not tag else "char_bends_%s%s.json" % (name, tag))
    res = json.load(open(PATH)) if PATH.exists() else {}
    for m in ms:
        for j in range(jlo, jhi + 1):                 # a window can be split over several processes (each with its own tag = its own file)
            cq = Fraction(m) + Fraction(j, 64)
            key = "%s|%s|%d" % (name, cq, N)
            if key in res:
                continue
            t0 = time.time()
            case_ = e30.case("F", name, name, float(cq), N, q=q)
            spec = e30.build_spec(case_)
            with ccm.working_precision(256):
                tab = cg.general_tables(spec, cq, N)
                gs = ccm.ground_state(None, N, tab)
                v = float(gs["even_eigs"][0].log().mid())
                ok = bool(gs["simple_even"])
            res[key] = {"name": name, "c": float(cq), "m": m, "j": j, "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
            print("%s c=%s N=%d: done in %.0f s (simple and even: %s)" % (name, cq, N, time.time() - t0, ok), flush=True)
            PATH.write_text(json.dumps(res, indent=1))


def outcome(name):
    res = json.load(open(PATH))
    pred = json.load(open(OUT / ("char_bends_prediction_%s.json" % name)))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("%s near whole-number values m of the true cut-off: curvature of the measured ln eps against the curvature of the summed law (numbers 2 to %d)" % (name, NMAX))
    rms = {}
    for m in sorted(int(k) for k in pred):
        rows = sorted((v["j"], v["ln_eps"]) for v in res.values() if v["name"] == name and v["m"] == m)
        if len(rows) < 29:
            pr("   m = %d: only %d of 29 cut-offs yet" % (m, len(rows)))
            continue
        v = np.array([r[1] for r in rows]); c = grid_c(m); cc = c[1:-1]
        m2 = d2(v); w2 = np.array(pred[str(m)]["law_d2"])
        lo = cc < m - 1e-9
        a = m2[lo] - np.polyval(np.polyfit(cc[lo], m2[lo], 1), cc[lo]); b = w2[lo] - np.polyval(np.polyfit(cc[lo], w2[lo], 1), cc[lo])
        rms[m] = float(a.std())
        pr("   m = %d (chi = %+d): below m: correlation %+.3f; rms of the measured curvature (line removed) %.1f, of the law %.1f" % (m, ph.chi(name, m), float(np.corrcoef(a, b)[0, 1]), a.std(), b.std()))
        pr("        measured  %s" % "  ".join("%+5.0f" % x for x in m2[5:24]))
        pr("        law sum   %s" % "  ".join("%+5.0f" % x for x in w2[5:24]))
    (OUT / ("char_bends_%s.txt" % name)).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "predict":
        predict(a[1], [int(x) for x in a[2].split(",")])
    elif a[0] == "run":
        run(a[1], [int(x) for x in a[2].split(",")], int(a[3]), a[4] if len(a) > 4 else "", int(a[5]) if len(a) > 5 else -18, int(a[6]) if len(a) > 6 else 10)
    else:
        outcome(a[1])
