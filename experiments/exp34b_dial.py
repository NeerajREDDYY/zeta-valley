"""Experiment 34, part 2: the "dial".  Bends below whole-number cut-offs along a family that leaves the product over primes step by step.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34b_dial.py predict                (reads no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34b_dial.py run 1/2 20 320 [jlo jhi]
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34b_dial.py outcome

Family of experiment 14 at modulus 7 (src/zv/ccm_family.py):  f_t = (L(s, chi_7) + t g(s)) / (1 + t).  t = 0 is the true
L-function of the odd real character mod 7; every member has the same functional equation; for t > 0 there is no product
over primes.  Positive up to cut-off 136 (t = 1/4), 60 (t = 1/2), 53.7 (t = 1): far above the windows used here.
Idea "log" (F34.1): the bend below k, against the summed single-wave law of the same member, is B_t(k) / a_t(k), with
B_t(k) the coefficient of k^-s in ln f_t(s).  So the bend below a composite number should GROW with t along a known curve
(and reverse its sign below some numbers), and below 26 it should stay zero for every t.
Measures as in exp34_dh_bends.py.  Output: results/exp34/dial_prediction.txt, dial_t<t>_k<k>_N<N>.json, dial_outcome.txt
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
TS = ("0", "1/4", "1/2", "1")
KS = (18, 19, 20, 22, 23, 24, 26, 27, 29, 30)
REF = (19, 23, 29)                 # cannot be split: B_t(k) = a_t(k) for every t
AMIN = 0.25                        # windows whose law weight |a_t(k)| is below this are left out of the ratio


def tkey(t):
    return str(t).replace("/", "_")


def values(t):
    if Fraction(t) == 0:
        return [1.0, 1.0, -1.0, 1.0, -1.0, -1.0, 0.0]
    from zv import ccm, ccm_family as fam
    with ccm.working_precision(128):
        return [float(v.mid()) if hasattr(v, "mid") else float(v) for v in fam.family_values(7, 1, t)]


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


def name_of(t):
    return "fam7t" + tkey(t)


def register(t):
    ph.FAM[name_of(t)] = (7, 1 / 8, values(t), (4.0, 9.0))


def grid(k, jlo=-18, jhi=0):
    return np.array([k + j / 64 for j in range(jlo, jhi + 1)])


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def measures(t, k, v):
    name = name_of(t)
    c = grid(k); cc = c[1:-1]
    det = lambda z: z - np.polyval(np.polyfit(cc, z, 1), cc)
    y = det(d2(np.asarray(v)))
    law = det(d2(part(name, c, 2, 600)))
    M = np.column_stack([det(d2(part(name, c, 2, 12))), det(d2(part(name, c, 13, 600)))])
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(y.std() / law.std()), float(np.corrcoef(y, law)[0, 1]), float(coef[0]), float(coef[1])


def projection(t, k, v):
    """Second measure (F34.2a, registered before any dial window was read): P = sum(D_meas D_law) / sum(D_law^2), 17 steps below k."""
    c = grid(k)
    y = d2(np.asarray(v)); L = d2(part(name_of(t), c, 2, 600))
    return float((y * L).sum() / (L * L).sum())


def predict():
    OUT.mkdir(exist_ok=True)
    lines = ["Dial family at modulus 7: a_t(k), B_t(k) = coefficient of k^-s in ln f_t(s), and the ratio B/a that the idea 'log' predicts for the bend",
             "   k    d = k/7  " + "".join("|  t = %-4s  a       B      B/a   " % t for t in TS)]
    pred = {}
    for t in TS:
        a = values(t); B = log_coeffs(a, 32)
        pred[t] = {str(k): {"a": a[(k - 1) % 7], "B": B[k]} for k in range(8, 31) if k % 7}
    for k in KS:
        row = "  %2d    %5.2f    " % (k, k / 7)
        for t in TS:
            p = pred[t][str(k)]
            row += "|          %+.3f  %+.3f  %s  " % (p["a"], p["B"], ("%+5.2f" % (p["B"] / p["a"])) if abs(p["a"]) >= AMIN else "  -  ")
        lines.append(row + ("   (reference)" if k in REF else ""))
    print("\n".join(lines))
    (OUT / "dial_prediction.txt").write_text("\n".join(lines) + "\n")
    (OUT / "dial_prediction.json").write_text(json.dumps(pred, indent=1))


def run(t, k, N, jlo=-18, jhi=0):
    from zv import ccm, ccm_family as fam
    from zv import ccm_general as cg
    OUT.mkdir(exist_ok=True)
    spec = fam.family_spec(7, 1, t)
    path = OUT / ("dial_t%s_k%d_N%d.json" % (tkey(t), k, N))
    res = json.load(open(path)) if path.exists() else {}
    for j in range(jlo, jhi + 1):
        cq = Fraction(k) + Fraction(j, 64)
        key = "%s|%s|%d" % (t, cq, N)
        if key in res:
            continue
        t0 = time.time()
        with ccm.working_precision(256):
            tab = cg.general_tables(spec, cq, N)
            gs = ccm.ground_state(None, N, tab)
            v = float(gs["even_eigs"][0].log().mid())
            ok = bool(gs["simple_even"])
        res[key] = {"t": t, "c": float(cq), "m": k, "j": j, "N": N, "ln_eps": v, "simple_even": ok, "seconds": time.time() - t0}
        print("t=%s c=%s N=%d: done in %.0f s (simple and even: %s)" % (t, cq, N, time.time() - t0, ok), flush=True)
        path.write_text(json.dumps(res, indent=1))


def rows():
    vals = []
    for path in sorted(OUT.glob("dial_t*_k*_N*.json")):
        vals += list(json.load(open(path)).values())
    out = {}
    for t, k, N in sorted({(v["t"], v["m"], v["N"]) for v in vals}):
        r = dict((v["j"], v) for v in vals if v["t"] == t and v["m"] == k and v["N"] == N)
        if all(j in r for j in range(-18, 1)):
            out[(t, k, N)] = (np.array([r[j]["ln_eps"] for j in range(-18, 1)]), all(r[j]["simple_even"] for j in range(-18, 1)))
    return out


def outcome():
    pred = json.load(open(OUT / "dial_prediction.json"))
    got = rows()
    out = []

    def pr(s=""):
        out.append(s); print(s)

    for t in TS:
        register(t)
    pr("Dial family at modulus 7: bends below whole numbers k.  s = rms ratio to the member's own summed law (with the correlation); a, b = the two parts")
    table = {}
    for (t, k, N), (v, ok) in sorted(got.items(), key=lambda x: (Fraction(x[0][0]), x[0][1], x[0][2])):
        table[(t, k, N)] = measures(t, k, v) + (ok,)
    res = []
    for t in TS:
        sizes = sorted({n for (tt, _, n) in table if tt == t})
        for N in sizes:
            sel = {k: table[(t, k, N)] for (tt, k, n) in table if tt == t and n == N}
            ref = [sel[k][3] for k in REF if k in sel]
            pr()
            pr("   t = %s, matrix size %d: mean b of the references %s" % (t, N, ("%.3f (%s)" % (float(np.mean(ref)), ", ".join("%d: %.3f" % (k, sel[k][3]) for k in REF if k in sel))) if ref else "none yet"))
            pr("       k    d     simple    s     corr      a        b     |  r = b / mean b(ref)   'log' B/a    difference")
            for k in sorted(sel):
                s, cor, aa, bb, ok = sel[k]
                p = pred[t][str(k)]
                line = "      %2d  %5.2f    %s    %.3f  %+.3f   %+.3f   %+.3f   |" % (k, k / 7, "yes" if ok else "NO ", s, cor, aa, bb)
                if k in REF:
                    line += "      (reference)"
                elif abs(p["a"]) < AMIN:
                    line += "      (law weight %.3f too small for a ratio)" % p["a"]
                elif ref:
                    r = bb / float(np.mean(ref)); R = p["B"] / p["a"]
                    res.append({"t": t, "k": k, "N": N, "r": r, "log": R})
                    line += "       %+.3f            %+.2f        %.3f" % (r, R, abs(r - R))
                pr(line)
    if res:
        pr()
        pr("The dose-response, number by number (r measured / 'log' predicted), t = " + ", ".join(TS))
        for k in KS:
            cells = []
            for t in TS:
                x = [z for z in res if z["t"] == t and z["k"] == k]
                cells.append("%+.2f / %+.2f" % (x[0]["r"], x[0]["log"]) if x else "      -      ")
            if any("/" in c for c in cells):
                pr("   k = %2d:   %s" % (k, "     ".join(cells)))
        x = np.array([z["log"] for z in res]); y = np.array([z["r"] for z in res])
        pr()
        pr("all %d windows: within 0.3 of 'log': %d;  correlation of r with 'log': %+.3f;  slope of r against 'log' (through zero): %.3f"
           % (len(res), int((abs(x - y) <= 0.3).sum()), float(np.corrcoef(x, y)[0, 1]) if len(res) > 2 else float("nan"), float((x * y).sum() / (x * x).sum())))
        new = [z for z in res if Fraction(z["t"]) > 0]
        if new:
            x = np.array([z["log"] for z in new]); y = np.array([z["r"] for z in new])
            pr("members with t > 0 only (%d windows): within 0.3 of 'log': %d;  correlation %+.3f;  slope %.3f"
               % (len(new), int((abs(x - y) <= 0.3).sum()), float(np.corrcoef(x, y)[0, 1]) if len(new) > 2 else float("nan"), float((x * y).sum() / (x * x).sum())))
    pr()
    pr("SECOND MEASURE (F34.2a): r_P = P(k) / mean P of the three references of the same member;  P = sum(D_meas x D_law) / sum(D_law^2), nothing fitted")
    res2 = []
    for t in TS:
        for N in sorted({n for (tt, _, n) in got if tt == t}):
            P = {k: projection(t, k, got[(t, k, N)][0]) for (tt, k, n) in got if tt == t and n == N}
            ref = [P[k] for k in REF if k in P]
            pr("   t = %s, size %d: P of the references: %s" % (t, N, ", ".join("%d: %+.3f" % (k, P[k]) for k in REF if k in P) or "none yet"))
            for k in sorted(P):
                p = pred[t][str(k)]
                if k in REF or abs(p["a"]) < AMIN or not ref:
                    continue
                r = P[k] / float(np.mean(ref)); R = p["B"] / p["a"]
                res2.append({"t": t, "k": k, "N": N, "rP": r, "log": R})
                pr("      k = %2d:  P = %+.3f   r_P = %+.3f   'log' %+.2f   difference %.3f" % (k, P[k], r, R, abs(r - R)))
    if res2:
        pr()
        pr("The dose-response by the second measure (r_P measured / 'log' predicted), t = " + ", ".join(TS))
        for k in KS:
            cells = []
            for t in TS:
                x = [z for z in res2 if z["t"] == t and z["k"] == k]
                cells.append("%+.2f / %+.2f" % (x[0]["rP"], x[0]["log"]) if x else "      -      ")
            if any("/" in c for c in cells):
                pr("   k = %2d:   %s" % (k, "     ".join(cells)))
        for label, sel in (("all windows", res2), ("members with t > 0", [z for z in res2 if Fraction(z["t"]) > 0])):
            if len(sel) > 2:
                x = np.array([z["log"] for z in sel]); y = np.array([z["rP"] for z in sel])
                pr("%s (%d): within 0.3 of 'log': %d;  correlation %+.3f;  slope through zero %.3f" % (label, len(sel), int((abs(x - y) <= 0.3).sum()), float(np.corrcoef(x, y)[0, 1]), float((x * y).sum() / (x * x).sum())))
    (OUT / "dial_outcome.txt").write_text("\n".join(out) + "\n")
    (OUT / "dial_outcome.json").write_text(json.dumps({"b": res, "P": res2}, indent=1))


if __name__ == "__main__":
    arg = sys.argv[1:]
    if arg[0] == "predict":
        predict()
    elif arg[0] == "run":
        run(arg[1], int(arg[2]), int(arg[3]), int(arg[4]) if len(arg) > 4 else -18, int(arg[5]) if len(arg) > 5 else 0)
    else:
        outcome()
