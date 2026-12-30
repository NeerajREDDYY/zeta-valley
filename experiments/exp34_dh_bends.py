"""Experiment 34: the bends below whole-number cut-offs in a function WITHOUT a product over primes.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34_dh_bends.py predict            (reads no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34_dh_bends.py run 14 240 [jlo jhi]
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp34_dh_bends.py outcome

The Davenport-Heilbronn function f(s) = sum a(n) n^-s has the coefficients a = (1, kappa, -kappa, -1, 0) with period 5
and the functional equation of an odd character mod 5, but no Euler product.  Its truncated Weil form has a term at
EVERY whole number k (not a multiple of 5), with the weight c(k) = coefficient of k^-s in -f'/f.  The lowest eigenvalue
is small and positive up to a cut-off of about 30.5 (experiment 30), so the curve ln eps(c) exists there.

Three ideas about the bend just below a whole number k, measured against the summed single-wave law (which bends below
every k with the weight a(k)):
    "log"   : the bend goes with b(k) = c(k) / ln k, the coefficient of k^-s in ln f(s)   ->  ratio b(k) / a(k)
    "kind"  : the bend goes with the kind of number, as in zeta: 1 for a prime, 1/j for p^j, 0 for a composite number
    "all"   : the bend is that of the summed law at every k                                ->  ratio 1
For zeta and the characters "log" and "kind" are the same thing (b(k) = chi(k) / j for p^j, 0 otherwise).  Here they differ.

Grid as before: c = k - 18/64 ... k in steps of 1/64 (19 cut-offs; the measures use the part below k), one matrix size,
certified program at 256 bits.  Curvature = second difference in c.  Measures as in exp33zza: s (rms ratio, with the
correlation) and the two parts a (numbers 2..12) and b (numbers 13..600).
Output: results/exp34/prediction.json, results/exp34/runs_k<k>.json, results/exp34/outcome.txt
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
import exp33zh_char_bends as zh
from exp33zi_bend_weights import factor
from exp33zy_two_parts import part

OUT = Path(__file__).resolve().parents[1] / "results" / "exp34"
KAPPA = (math.sqrt(10 - 2 * math.sqrt(5)) - 2) / (math.sqrt(5) - 1)
A = [1.0, KAPPA, -KAPPA, -1.0, 0.0]
ph.FAM["dh"] = (5, 1 / 8, A, (4.0, 9.0))          # conductor 5, odd: the constant of the smooth zero count is 1/8
zh.Q["dh"] = 5
REF = (7, 11, 13, 17, 19, 23)                      # whole numbers that cannot be split: b(k) = a(k) exactly
KS = (7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 21, 22, 23, 24)


def a(n):
    return A[(n - 1) % 5]


def log_coeffs(nmax):
    """b(n) = coefficient of n^-s in ln f(s);  a(n) ln n = sum over d | n of c(d) a(n/d),  b = c / ln."""
    c = [0.0] * (nmax + 1)
    for n in range(2, nmax + 1):
        tot = a(n) * math.log(n)
        for d in range(2, n):
            if n % d == 0:
                tot -= c[d] * a(n // d)
        c[n] = tot
    return [0.0, 0.0] + [c[n] / math.log(n) for n in range(2, nmax + 1)]


def kind_ratio(k):
    f = factor(k)
    return 1.0 / list(f.values())[0] if len(f) == 1 else 0.0


def grid(k, jlo=-18, jhi=0):
    return np.array([k + j / 64 for j in range(jlo, jhi + 1)])


def d2(v, h=1 / 64):
    return (v[2:] - 2 * v[1:-1] + v[:-2]) / h ** 2


def measures(k, v):
    """v: ln eps at c = k - 18/64 ... k (19 values).  Returns s, correlation, a, b (as in exp33zza_size_check_batch)."""
    c = grid(k); cc = c[1:-1]
    det = lambda z: z - np.polyval(np.polyfit(cc, z, 1), cc)
    y = det(d2(np.asarray(v)))
    law = det(d2(part("dh", c, 2, 600)))
    M = np.column_stack([det(d2(part("dh", c, 2, 12))), det(d2(part("dh", c, 13, 600)))])
    coef, *_ = np.linalg.lstsq(M, y, rcond=None)
    return float(y.std() / law.std()), float(np.corrcoef(y, law)[0, 1]), float(coef[0]), float(coef[1])


def projection(k, v, name="dh"):
    """Second measure (chosen after the first seven windows were seen): the measured curvature projected on the law's
    curvature on the 17 steps below k, nothing fitted and no line removed:  P = sum(D_meas D_law) / sum(D_law^2)."""
    c = grid(k)
    y = d2(np.asarray(v)); L = d2(part(name, c, 2, 600))
    return float((y * L).sum() / (L * L).sum()), float(y[-1]), float(L[-1])


def rows():
    """k -> (N, 19 values) for every complete window, per matrix size: dict (k, N) -> array"""
    vals = []
    for path in sorted(OUT.glob("char_bends_dh_k*.json")):
        vals += list(json.load(open(path)).values())
    out = {}
    for k, N in sorted({(v["m"], v["N"]) for v in vals}):
        r = dict((v["j"], v) for v in vals if v["m"] == k and v["N"] == N)
        if all(j in r for j in range(-18, 1)):
            out[(k, N)] = (np.array([r[j]["ln_eps"] for j in range(-18, 1)]), all(r[j]["simple_even"] for j in range(-18, 1)))
    return out


def predict():
    OUT.mkdir(exist_ok=True)
    b = log_coeffs(40)
    lines = ["Davenport-Heilbronn function: a(k), b(k) = coefficient of k^-s in ln f(s), and the bend ratio that each idea predicts (kappa = %.6f)" % KAPPA,
             "    k    d = k/5    a(k)      b(k)     'log' b/a   'kind'   'all'"]
    pred = {}
    for k in range(2, 31):
        if a(k) == 0:
            continue
        pred[str(k)] = {"a": a(k), "b": b[k], "log": b[k] / a(k), "kind": kind_ratio(k), "all": 1.0}
        lines.append("   %2d    %5.2f    %+.4f   %+.4f    %+.3f      %.2f     1" % (k, k / 5, a(k), b[k], b[k] / a(k), kind_ratio(k)))
    print("\n".join(lines))
    (OUT / "prediction.json").write_text(json.dumps(pred, indent=1))
    (OUT / "prediction.txt").write_text("\n".join(lines) + "\n")


def run(k, N, jlo=-18, jhi=0):
    OUT.mkdir(exist_ok=True)
    zh.OUT = OUT
    zh.run("dh", [k], N, "_k%d_N%d" % (k, N), jlo, jhi)


def outcome():
    pred = json.load(open(OUT / "prediction.json"))
    got = rows()
    out = []

    def pr(s=""):
        out.append(s); print(s)

    pr("Davenport-Heilbronn function: bends below whole numbers k.  s = rms ratio to the summed law (with the correlation); a, b = the two parts")
    pr("    k    d     size   simple   s      corr      a        b     |  predicted ratio: 'log'  'kind'  'all'")
    table = {}
    for (k, N), (v, ok) in sorted(got.items()):
        s, cor, aa, bb = measures(k, v)
        table[(k, N)] = (s, cor, aa, bb)
        p = pred[str(k)]
        pr("   %2d  %5.2f   %4d    %s    %.3f   %+.3f   %+.3f   %+.3f   |        %+.2f    %.2f    1%s"
           % (k, k / 5, N, "yes" if ok else "NO ", s, cor, aa, bb, p["log"], p["kind"], "     (reference)" if k in REF else ""))
    pr()
    pr("Ratio r(k) = b(k) / mean b of the reference numbers of the same matrix size (those that cannot be split, d >= 2.5); for d < 2.5: s x sign of the correlation over the same for the references of that size")
    pr("    k    size    measure   r measured  |  'log'   'kind'   'all'  |  nearest idea   |r - 'log'|")
    res = []
    for N in sorted({n for _, n in table}):
        for big in (True, False):
            sel = [(k, table[(k, N)]) for (k, n) in table if n == N and (k / 5 >= 2.5) == big]
            ref = [t for k, t in sel if k in REF]
            if not ref:
                if sel:
                    pr("   (size %d, %s: no reference number yet)" % (N, "d >= 2.5" if big else "d < 2.5"))
                continue
            val = (lambda t: t[3]) if big else (lambda t: t[0] * math.copysign(1, t[1]))
            m = float(np.mean([val(t) for t in ref]))
            for k, t in sorted(sel):
                if k in REF:
                    continue
                r = val(t) / m
                p = pred[str(k)]
                near = min(("log", "kind", "all"), key=lambda h: abs(r - p[h]))
                res.append((k, N, r, p, near))
                pr("   %2d    %4d     %s       %+.3f     |  %+.2f    %.2f     1    |  %-5s           %.3f" % (k, N, "b" if big else "s", r, p["log"], p["kind"], near, abs(r - p["log"])))
    if res:
        n_log = sum(1 for x in res if abs(x[2] - x[3]["log"]) <= 0.3)
        pr()
        pr("within 0.3 of 'log': %d of %d;  of 'kind': %d;  of 'all': %d.   nearest idea: log %d, kind %d, all %d"
           % (n_log, len(res), sum(1 for x in res if abs(x[2] - x[3]["kind"]) <= 0.3), sum(1 for x in res if abs(x[2] - 1) <= 0.3),
              sum(1 for x in res if x[4] == "log"), sum(1 for x in res if x[4] == "kind"), sum(1 for x in res if x[4] == "all")))
    pr()
    pr("SECOND MEASURE, chosen after the first seven windows were seen (the two regressors of the fit above are almost the same curve")
    pr("in these windows, correlation -0.8 to -0.98, so a and b are not stable):  P = sum(D_meas x D_law) / sum(D_law^2) on the 17 steps below k,")
    pr("nothing fitted, no line removed.  r_P = P(k) / mean P of the references of the same matrix size.  On the old windows (zeta, three characters)")
    pr("this measure gives composite numbers +0.1 (characters) and squares 0.49 to 0.63, so it has an offset of about +0.1.")
    pr("    k    size     P      last step: measured / law    r_P    |  'log'   'kind'   'all'  |  nearest")
    res2 = []
    for N in sorted({n for _, n in got}):
        P = {k: projection(k, got[(k, n)][0]) for (k, n) in got if n == N}
        ref = [P[k][0] for k in P if k in REF]
        for k in sorted(P):
            p = pred[str(k)]
            if k in REF or not ref:
                pr("   %2d    %4d   %+.3f      %+7.1f / %+7.1f                 |                          |  %s" % (k, N, P[k][0], P[k][1], P[k][2], "(reference)" if k in REF else "(no reference yet)"))
                continue
            r = P[k][0] / float(np.mean(ref))
            near = min(("log", "kind", "all"), key=lambda h: abs(r - p[h]))
            res2.append({"k": k, "N": N, "rP": r, "log": p["log"], "kind": p["kind"], "nearest": near})
            pr("   %2d    %4d   %+.3f      %+7.1f / %+7.1f      %+.3f   |  %+.2f    %.2f     1    |  %s" % (k, N, P[k][0], P[k][1], P[k][2], r, p["log"], p["kind"], near))
    if res2:
        x = np.array([z["log"] for z in res2]); y = np.array([z["rP"] for z in res2])
        pr()
        pr("second measure: within 0.3 of 'log': %d of %d;  of 'kind': %d;  of 'all': %d;  nearest idea: log %d, kind %d, all %d;  correlation of r_P with 'log': %+.3f"
           % (int((abs(x - y) <= 0.3).sum()), len(res2), sum(1 for z in res2 if abs(z["rP"] - z["kind"]) <= 0.3), sum(1 for z in res2 if abs(z["rP"] - 1) <= 0.3),
              sum(1 for z in res2 if z["nearest"] == "log"), sum(1 for z in res2 if z["nearest"] == "kind"), sum(1 for z in res2 if z["nearest"] == "all"),
              float(np.corrcoef(x, y)[0, 1]) if len(res2) > 2 else float("nan")))
    (OUT / "outcome_second_measure.json").write_text(json.dumps(res2, indent=1))
    (OUT / "outcome.txt").write_text("\n".join(out) + "\n")
    (OUT / "outcome.json").write_text(json.dumps([{"k": k, "N": N, "r": r, "log": p["log"], "kind": p["kind"], "nearest": near} for k, N, r, p, near in res], indent=1))


if __name__ == "__main__":
    arg = sys.argv[1:]
    if arg[0] == "predict":
        predict()
    elif arg[0] == "run":
        run(int(arg[1]), int(arg[2]), int(arg[3]) if len(arg) > 3 else -18, int(arg[4]) if len(arg) > 4 else 0)
    else:
        outcome()
