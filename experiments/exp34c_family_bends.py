"""Experiment 34, part 3: the bends below whole-number cut-offs in other members of the families of experiment 14.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34c_family_bends.py predict 13 2 inf 33,34,35,36,37,38,40,41,42,43 37,41,43
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34c_family_bends.py run 13 2 inf 33 320 [jlo jhi]
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34c_family_bends.py outcome 13 2 inf

Member f_t of the family at the prime modulus q built on the complex pair chi_k (src/zv/ccm_family.py); t = inf is the
function g alone (functional equation of the real character mod q, no product over primes).  The idea "log" (F34.1):
the bend below k, against the member's own summed single-wave law, is B(k)/a(k), B(k) = coefficient of k^-s in ln f(s).
Measure: the raw projection P (F34.2a): P = sum(D_meas D_law)/sum(D_law^2) on the 17 steps below k, nothing fitted;
r_P = P(k) / mean P of the reference numbers (which cannot be split, so that B = a).
Files: results/exp34/fam<q>_<k>_t<t>_prediction.txt/.json, fam<q>_<k>_t<t>_k<k>_N<N>.json, fam<q>_<k>_t<t>_outcome.txt
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
from exp33zy_two_parts import part

OUT = Path(__file__).resolve().parents[1] / "results" / "exp34"
AMIN = 0.25


def tkey(t):
    return str(t).replace("/", "_")


def tag(q, kp, t):
    return "fam%d_%d_t%s" % (q, kp, tkey(t))


def values(q, kp, t):
    from zv import ccm, ccm_family as fam
    with ccm.working_precision(128):
        return [float(v.mid()) if hasattr(v, "mid") else float(v) for v in fam.family_values(q, kp, t)]


def parity(q):
    return ((q - 1) // 2) % 2


def log_coeffs(a, nmax):
    q = len(a)
    A = lambda n: a[(n - 1) % q]
    c = [0.0] * (nmax + 1)
    for n in range(2, nmax + 1):
        tot = A(n) * math.log(n)
        for d in range(2, n):
            if n % d == 0:
                tot -= c[d] * A(n // d)
        c[n] = tot
    return [0.0, 0.0] + [c[n] / math.log(n) for n in range(2, nmax + 1)]


def register(q, kp, t):
    name = tag(q, kp, t)
    ph.FAM[name] = (q, 1 / 8 if parity(q) else -1 / 8, values(q, kp, t), (4.0, 9.0))
    return name


def grid(k, jlo=-18, jhi=0):
    return np.array([k + j / 64 for j in range(jlo, jhi + 1)])


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def projection(name, k, v):
    c = grid(k)
    y = d2(np.asarray(v)); L = d2(part(name, c, 2, 600))
    return float((y * L).sum() / (L * L).sum()), float(y[-1]), float(L[-1])


def predict(q, kp, t, ks, refs):
    OUT.mkdir(exist_ok=True)
    a = values(q, kp, t); B = log_coeffs(a, max(ks) + 1)
    lines = ["Member t = %s of the family at modulus %d (pair %d, %s): a(k), B(k) = coefficient of k^-s in ln f(s), and the ratio B/a that the idea 'log' predicts"
             % (t, q, kp, "odd" if parity(q) else "even"),
             "a(1..%d) = %s" % (q, " ".join("%+.4f" % x for x in a)),
             "    k    d = k/%d    a(k)      B(k)      B/a" % q]
    pred = {}
    for k in ks:
        ak = a[(k - 1) % q]
        pred[str(k)] = {"a": ak, "B": B[k], "ref": k in refs}
        lines.append("   %2d    %5.2f    %+.4f   %+.4f   %s%s" % (k, k / q, ak, B[k], ("%+6.2f" % (B[k] / ak)) if abs(ak) >= AMIN else "   -  ", "    (reference)" if k in refs else ""))
    print("\n".join(lines))
    (OUT / (tag(q, kp, t) + "_prediction.txt")).write_text("\n".join(lines) + "\n")
    (OUT / (tag(q, kp, t) + "_prediction.json")).write_text(json.dumps(pred, indent=1))


def run(q, kp, t, k, N, jlo=-18, jhi=0):
    from zv import ccm, ccm_family as fam
    from zv import ccm_general as cg
    OUT.mkdir(exist_ok=True)
    spec = fam.family_spec(q, kp, t)
    path = OUT / ("%s_k%d_N%d.json" % (tag(q, kp, t), k, N))
    res = json.load(open(path)) if path.exists() else {}
    for j in range(jlo, jhi + 1):
        cq = Fraction(k) + Fraction(j, 64)
        key = "%s|%s|%d" % (tag(q, kp, t), cq, N)
        if key in res:
            continue
        t0 = time.time()
        with ccm.working_precision(256):
            tab = cg.general_tables(spec, cq, N)
            gs = ccm.ground_state(None, N, tab)
            v = float(gs["even_eigs"][0].log().mid())
            ok = bool(gs["simple_even"])
        res[key] = {"c": float(cq), "m": k, "j": j, "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
        print("%s c=%s N=%d: done in %.0f s (simple and even: %s)" % (tag(q, kp, t), cq, N, time.time() - t0, ok), flush=True)
        path.write_text(json.dumps(res, indent=1))


def outcome(q, kp, t):
    name = register(q, kp, t)
    pred = json.load(open(OUT / (tag(q, kp, t) + "_prediction.json")))
    got = {}
    for path in sorted(OUT.glob("%s_k*_N*.json" % tag(q, kp, t))):
        vals = list(json.load(open(path)).values())
        r = dict((v["j"], v) for v in vals)
        if vals and all(j in r for j in range(-18, 1)):
            got[(vals[0]["m"], vals[0]["N"])] = (np.array([r[j]["ln_eps"] for j in range(-18, 1)]), all(r[j]["simple_even"] for j in range(-18, 1)))
    out = []

    def pr(s=""):
        out.append(s); print(s)

    pr("Member t = %s of the family at modulus %d (pair %d): bends below whole numbers k, raw projection P on the member's own summed law" % (t, q, kp))
    pr("    k    d     size  simple     P      last step: measured / law     r_P     'log' B/a    difference")
    res = []
    for N in sorted({n for _, n in got}):
        P = {k: projection(name, k, got[(k, n)][0]) for (k, n) in got if n == N}
        ref = [P[k][0] for k in P if pred[str(k)]["ref"]]
        for k in sorted(P):
            p = pred[str(k)]
            line = "   %2d  %5.2f   %4d   %s   %+.3f      %+7.1f / %+7.1f   " % (k, k / q, N, "yes" if got[(k, N)][1] else "NO ", P[k][0], P[k][1], P[k][2])
            if p["ref"]:
                line += "   (reference)"
            elif abs(p["a"]) < AMIN:
                line += "   (law weight %.3f too small for a ratio)" % p["a"]
            elif ref:
                r = P[k][0] / float(np.mean(ref)); R = p["B"] / p["a"]
                res.append({"k": k, "N": N, "rP": r, "log": R})
                line += "   %+.3f     %+.2f        %.3f" % (r, R, abs(r - R))
            pr(line)
    if len(res) > 2:
        x = np.array([z["log"] for z in res]); y = np.array([z["rP"] for z in res])
        tol = np.maximum(0.3, 0.3 * abs(x))
        pr()
        pr("%d windows: within the tolerance (0.3, or 30%% of the predicted value if that is larger) of 'log': %d;  correlation of r_P with 'log': %+.3f;  slope through zero: %.3f"
           % (len(res), int((abs(x - y) <= tol).sum()), float(np.corrcoef(x, y)[0, 1]), float((x * y).sum() / (x * x).sum())))
    (OUT / (tag(q, kp, t) + "_outcome.txt")).write_text("\n".join(out) + "\n")
    (OUT / (tag(q, kp, t) + "_outcome.json")).write_text(json.dumps(res, indent=1))


if __name__ == "__main__":
    arg = sys.argv[1:]
    q, kp, t = int(arg[1]), int(arg[2]), arg[3]
    if arg[0] == "predict":
        predict(q, kp, t, [int(x) for x in arg[4].split(",")], [int(x) for x in arg[5].split(",")])
    elif arg[0] == "run":
        run(q, kp, t, int(arg[4]), int(arg[5]), int(arg[6]) if len(arg) > 6 else -18, int(arg[7]) if len(arg) > 7 else 0)
    else:
        outcome(q, kp, t)
