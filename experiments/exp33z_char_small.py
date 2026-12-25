"""Experiment 33, part 26: a character at SMALL d = cut-off / conductor.  Which cut-off decides whether a number makes
a wave: the true cut-off c (rule C) or d (rule D)?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33z_char_small.py run chi4 1 4 1/32 120,180
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33z_char_small.py predict chi4 3 1.5 3
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33z_char_small.py outcome chi4 3 1.5 3

For chi mod 4 and d between 1.5 and 3 the number 3 is ABOVE d but BELOW the true cut-off c = 4 d = 6 to 12.
Method (as for zeta at small cut-offs, F33.15): the same matrix sizes at every cut-off, plain certified program at
256 bits, because the lowest eigenvalue is not tiny there.  ln eps at the largest size, cubic trend removed on the window.
States: results/exp33/char_small/<name>.json.  Outputs: results/exp33/char_small_prediction_<name>_n<number>.json, char_small_<name>_n<number>.txt
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results" / "exp33"
OUT = ROOT / "char_small"
Q = {"chi3": 3, "chi4": 4, "chi5": 5, "chi7": 7}


def run(name, d1, d2, step, sizes):
    import exp30_runs as e30
    import exp33k_character_waves as k33
    from zv import ccm
    from zv import ccm_general as cg
    q = Q[name]
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / (name + ".json")
    res = json.load(open(path)) if path.exists() else {}
    dq = Fraction(d1)
    while dq <= Fraction(d2):
        cq = dq * q
        for N in sizes:
            key = "%s|%d" % (dq, N)
            if key in res:
                continue
            t0 = time.time()
            if name in k33.EXTRA:
                vals, parity, index = k33.EXTRA[name]
                spec = cg.character_spec(name, vals, parity, q)
            else:
                case_ = e30.case("F", name, name, float(cq), N, q=q)
                spec = e30.build_spec(case_)
            with ccm.working_precision(256):
                tab = cg.general_tables(spec, cq, N)
                gs = ccm.ground_state(None, N, tab)
                v = float(gs["even_eigs"][0].log().mid())
                ok = bool(gs["simple_even"])
            res[key] = {"d": float(dq), "cutoff": str(cq), "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
            print("%s d=%s c=%s N=%d: ln eps = %.6f (simple and even: %s, %.0f s)" % (name, dq, cq, N, v, ok, time.time() - t0), flush=True)
            path.write_text(json.dumps(res, indent=1))
        dq += Fraction(step)


def fit(d, y, freqs):
    cols = []
    for f in freqs:
        cols += [np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d)]
    A = np.array(cols).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    res = y - A @ co
    return [((math.atan2(-co[2 * i + 1], co[2 * i]) / (2 * math.pi)) % 1.0, math.hypot(co[2 * i], co[2 * i + 1])) for i in range(len(freqs))], 1 - float(np.sum(res ** 2) / np.sum(y ** 2))


def law(name, n, lo, hi, step=1 / 32):
    """Phase and size of the wave of n by the law (weight chi(n)/sqrt(n), no factor K) on the window, fitted the same way."""
    import exp33o_phase_law as ph
    import exp33p_wave_formula as wf
    d = np.arange(lo, hi + 1e-9, step)
    t = ph.chi(name, n) / math.sqrt(n) * wf.term(name, n, d)
    (pa,), _ = fit(d, t, [n - 1 / n])
    return pa


def predict(name, n, lo, hi):
    p, a = law(name, n, lo, hi)
    out = {"family": name, "number": n, "window": [lo, hi], "frequency": n - 1 / n, "phase_law": p, "size_law_no_K": a}
    (ROOT / ("char_small_prediction_%s_n%d.json" % (name, n))).write_text(json.dumps(out, indent=1))
    print(json.dumps(out, indent=1))


def outcome(name, n, lo, hi, extra=()):
    import exp33p_wave_formula as wf
    res = json.load(open(OUT / (name + ".json")))
    sizes = sorted({v["N"] for v in res.values()})
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    pr("%s at small d: the wave of the number %d (%.3f swings per unit of d) on d = %g to %g" % (name, n, n - 1 / n, lo, hi))
    pl, al = law(name, n, lo, hi)
    pr("the law: phase %.3f, size %.4f (weight chi(n)/sqrt(n), no common factor)" % (pl, al))
    if extra:
        pr("fitted jointly with the waves at " + ", ".join("%.3f" % f for f in extra))
    for N in sizes:
        rows = sorted((v["d"], v["ln_eps"]) for v in res.values() if v["N"] == N and lo - 1e-9 <= v["d"] <= hi + 1e-9)
        d = np.array([r[0] for r in rows])
        y = wf.detr(d, np.array([r[1] for r in rows]))
        got, share_all = fit(d, y, [n - 1 / n] + list(extra))
        p, a = got[0]
        share = fit(d, y, [n - 1 / n])[1]
        off = (p - pl + 0.5) % 1.0 - 0.5
        pr("   matrix size %d (%d points, all proved simple and even: %s): the wave explains %.1f%%; phase %.3f (%+.3f from the law); size %.4f = %.2f of the law"
           % (N, len(d), all(v["simple_even"] for v in res.values() if v["N"] == N), 100 * share, p, off, a, a / al))
    (ROOT / ("char_small_%s_n%d.txt" % (name, n))).write_text("\n".join(out) + "\n")


def above(name, lo, hi, ns, extra, write=True):
    """Joint fit of the waves of the whole numbers ns (and the rhythms in extra) on d = lo..hi; table against the law."""
    import exp33p_wave_formula as wf
    q = Q[name]
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    fr = [n - 1 / n for n in ns] + list(extra)
    pr("%s, d = %g to %g (true cut-off %g to %g): joint fit of the waves of %s%s; cubic trend removed" % (name, lo, hi, lo * q, hi * q, ", ".join(str(n) for n in ns), (" and the rhythms " + ", ".join("%.3f" % f for f in extra)) if extra else ""))
    laws = {n: law(name, n, lo, hi) for n in ns}
    path = OUT / (name + ".json")
    res = json.load(open(path)) if (write and path.exists()) else {}
    sizes = sorted({v["N"] for v in res.values()})
    if not sizes:
        for n in ns:
            pr("   n = %2d (%.3f swings per unit): the law gives the phase %.3f and the size %.4f; n is %s" % (n, n - 1 / n, laws[n][0], laws[n][1], "ABOVE the true cut-off on the whole window" if n >= hi * q else ("below the true cut-off on the whole window" if n <= lo * q else "above the true cut-off on a part of the window")))
        return out
    for N in sizes:
        rows = sorted((v["d"], v["ln_eps"]) for v in res.values() if v["N"] == N and lo - 1e-9 <= v["d"] <= hi + 1e-9)
        d = np.array([r[0] for r in rows])
        y = wf.detr(d, np.array([r[1] for r in rows]))
        got, share = fit(d, y, fr)
        pr("  matrix size %d (%d points): the fitted waves together explain %.1f%%" % (N, len(d), 100 * share))
        for i, n in enumerate(ns):
            off = (got[i][0] - laws[n][0] + 0.5) % 1.0 - 0.5
            pr("   n = %2d (%.3f): phase %.3f, law %.3f, off %+.3f; size %.2f of the law   %s" % (n, fr[i], got[i][0], laws[n][0], off, got[i][1] / laws[n][1], "[n ABOVE the true cut-off on the whole window]" if n >= hi * q else ""))
    if write:
        (ROOT / ("char_small_%s_above_%g_%g.txt" % (name, lo, hi))).write_text("\n".join(out) + "\n")
    return out


def formulas(name, lo, hi):
    """Formula 1 (F33.21) and formula 3 (F33.37) against the measured wave of a small scan; main wave against the law."""
    import exp33o_phase_law as ph
    import exp33p_wave_formula as wf
    import exp33zb_formula3 as f3
    res = json.load(open(OUT / (name + ".json")))
    out = []

    def pr(s=""):
        out.append(s)
        print(s)

    n = ph.MAIN[name]
    pl, al = law(name, n, lo, hi)
    pr("%s, small scan, d = %g to %g; cubic trend removed" % (name, lo, hi))
    for N in sorted({v["N"] for v in res.values()}):
        rows = sorted((v["d"], v["ln_eps"]) for v in res.values() if v["N"] == N and lo - 1e-9 <= v["d"] <= hi + 1e-9)
        d = np.array([r[0] for r in rows])
        y = wf.detr(d, np.array([r[1] for r in rows]))
        w1 = wf.detr(d, wf.formula(name, d))
        w3 = wf.detr(d, f3.formula3(name, d, pair_curve=True))
        ((p, a),), share = fit(d, y, [n - 1 / n])
        pr("  matrix size %d (%d points, all proved simple and even: %s; rms of the wave %.4f)" % (N, len(d), all(v["simple_even"] for v in res.values() if v["N"] == N), y.std()))
        pr("     formula 1: correlation %.3f (rms %.4f);   formula 3: correlation %.3f (rms %.4f)" % (np.corrcoef(w1, y)[0, 1], w1.std(), np.corrcoef(w3, y)[0, 1], w3.std()))
        pr("     main wave (n = %d, %.3f swings per unit): explains %.1f%%; phase %.3f, law %.3f, off %+.3f; size %.2f of the law" % (n, n - 1 / n, 100 * share, p, pl, (p - pl + 0.5) % 1 - 0.5, a / al))
    (ROOT / ("char_small_%s_formulas.txt" % name)).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[0] == "run":
        run(a[1], a[2], a[3], a[4], [int(x) for x in a[5].split(",")])
    elif a[0] == "predict":
        predict(a[1], int(a[2]), float(a[3]), float(a[4]))
    elif a[0] in ("above", "above_law"):
        above(a[1], float(a[2]), float(a[3]), [int(x) for x in a[4].split(",")], [float(eval(t)) for t in a[5].split(",")] if len(a) > 5 else [], write=(a[0] == "above"))
    elif a[0] == "formulas":
        formulas(a[1], float(a[2]), float(a[3]))
    elif a[0] == "law":
        print(a[1], int(a[2]), "law: phase %.3f, size %.4f" % law(a[1], int(a[2]), float(a[3]), float(a[4])))
    elif a[0] == "outcome":
        outcome(a[1], int(a[2]), float(a[3]), float(a[4]), [float(eval(t)) for t in a[5].split(",")] if len(a) > 5 else ())
