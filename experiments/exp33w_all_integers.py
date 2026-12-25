"""Experiment 33, part 23: does EVERY whole number make a wave, not only the prime powers?

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33w_all_integers.py predict6        (reads no measured value)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33w_all_integers.py measure6 [names]
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33w_all_integers.py insample
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33w_all_integers.py outcome [names]

Background (F33.28): if the wobble of the zeros enters through the full exponential,
    exp(-2 pi i S(t)) = L(1/2 - it) / L(1/2 + it) = [sum_n chi(n) n^(-1/2) e^(i t ln n)] x [sum_m mu(m) chi(m) m^(-1/2) e^(-i t ln m)],
then every whole number n makes a single wave with the weight chi(n)/sqrt(n) (frequency n - 1/n), and every pair n > m
(m squarefree, no common factor) makes a wave at r = n/m with the weight mu(m) chi(n) chi(m)/sqrt(n m).  The cross term of
the "aliases" of the trial vector of Connes and Kastoris (their Remark 10.2) gives the same single waves for every whole
number, with the common factor (8/11)/C* = 0.704.  The first formula (F33.19, F33.21) had prime powers only, with the
weight 1/(m p^(m/2)) for p^m: no wave at 6, and half the size at 4.
Formula 2: K = 0.70 times [ singles n = 2..16 with chi(n)/sqrt(n)  +  pairs n > m >= 2, n <= 16, gcd 1, m squarefree,
r - 1/r >= 0.4, with mu(m) chi(n) chi(m)/sqrt(n m) ], phases and the factor A as in F33.19.
Output: results/exp33/all_integers_*.txt
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33o_phase_law as ph
import exp33p_wave_formula as wf

OUT = Path(__file__).resolve().parents[1] / "results" / "exp33"
K = 0.70
NMAX = 16


def mu(m):
    r, p = 1, 2
    while p * p <= m:
        if m % p == 0:
            m //= p
            if m % p == 0:
                return 0
            r = -r
        p += 1
    return -r if m > 1 else r


def formula2(fam, d, pairs=True, nmax=NMAX):
    d = np.asarray(d, dtype=float)
    W = np.zeros(len(d))
    ns = [n for n in range(2, nmax + 1) if ph.chi(fam, n)]
    for n in ns:
        W += ph.chi(fam, n) / math.sqrt(n) * wf.term(fam, n, d)
    if pairs:
        for n in ns:
            for m in ns:
                if n > m and math.gcd(n, m) == 1 and mu(m) and n / m - m / n >= 0.4:
                    W += mu(m) * ph.chi(fam, n) * ph.chi(fam, m) / math.sqrt(n * m) * wf.term(fam, n / m, d)
    return K * W


def pred6(fam):
    cond, C, vals, (d1, d2) = ph.FAM[fam]
    n = 6
    xs = (n + 1 / n) / 2
    dmid = 0.5 * (d1 + d2)
    r0 = math.atan(math.pi / (2 * math.log(2 * cond * dmid * xs))) / (2 * math.pi)
    phi = -C + (C + 0.25) * (2 / math.pi) * math.asin(1 / xs) - r0 - 0.125
    if ph.chi(fam, n) < 0:
        phi += 0.5
    mean_inv = math.log(d2 / d1) / (d2 - d1)
    rms = (1 / math.sqrt(n)) * (math.sqrt(2) / math.pi) / (xs * (xs * xs - 1) ** 0.25) * math.sqrt(mean_inv) / math.sqrt(2)
    return {"family": fam, "n": n, "frequency": n - 1 / n, "chi": ph.chi(fam, n), "phase": phi % 1.0, "rms_model": rms}


def fit(d, y, f):
    A = np.vstack([np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    return (math.atan2(-co[1], co[0]) / (2 * math.pi)) % 1.0, math.hypot(co[0], co[1]) / math.sqrt(2), float(1 - np.var(y - A @ co) / np.var(y))


def data(fam):
    if fam == "zeta":
        return wf.measured("zeta", 4, 10, True)
    return wf.measured(fam)


if __name__ == "__main__":
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    mode = sys.argv[1]
    if mode == "predict6":
        res = {}
        for fam in ("zeta", "chi7", "chi5"):
            p = pred6(fam)
            res[fam] = p
            pr("%-5s wave of the number 6: frequency %.4f, chi(6) = %+d, phase %.3f, model rms %.4f (0.70 x model: %.4f)"
               % (fam, p["frequency"], p["chi"], p["phase"], p["rms_model"], 0.7 * p["rms_model"]))
        (OUT / "all_integers_prediction6.json").write_text(json.dumps(res, indent=1))
    elif mode == "measure6":
        pred = json.load(open(OUT / "all_integers_prediction6.json"))
        names = sys.argv[2:] or ["zeta", "chi7"]
        for fam in names:
            p = pred[fam]
            d, le = data(fam)
            y = wf.detr(d, le)
            phi, rms, sh = fit(d, y, p["frequency"])
            dphi = ph.cyc(phi - p["phase"])
            ratio = rms / p["rms_model"]
            verdict = "HELD" if (abs(dphi) <= 0.125 and 0.3 <= ratio <= 1.2) else ("FAILED" if abs(dphi) > 0.25 else "weak")
            pr("%-5s number 6 (frequency 5.8333, %d points; the wave explains %.2f%%): phase predicted %.3f, measured %.3f (%+.3f);  size measured/model %.2f  ->  %s"
               % (fam, len(d), 100 * sh, p["phase"], phi, dphi, ratio, verdict))
            # a control: neighbouring frequencies where no whole number sits
            ctl = []
            for f in (5.3, 5.55, 6.1, 6.35):
                _, r2, _ = fit(d, y, f)
                ctl.append(r2 / p["rms_model"])
            pr("        control, size at frequencies with no whole number (5.3, 5.55, 6.1, 6.35), same unit: %s" % ", ".join("%.2f" % v for v in ctl))
        (OUT / ("all_integers_measure6_%s.txt" % "_".join(names))).write_text("\n".join(out) + "\n")
    elif mode == "insample":
        pr("Formula 1 (prime powers) against formula 2 (all whole numbers) on scans already read (NOT blind).  Correlation with the measured wave; rms.")
        for fam in ("zeta", "chi3", "chi4", "chi7", "chi12"):
            d, le = data(fam) if fam != "zeta" else wf.measured("zeta", 4, 12, True)
            y = wf.detr(d, le)
            w1 = wf.detr(d, wf.formula(fam, d))
            w2 = wf.detr(d, formula2(fam, d))
            w2s = wf.detr(d, formula2(fam, d, pairs=False))
            pr("   %-5s (%d points): formula 1: %.3f;  formula 2: %.3f (its single waves only: %.3f);  rms formula 1 %.4f, formula 2 %.4f, measured %.4f"
               % (fam, len(d), np.corrcoef(w1, y)[0, 1], np.corrcoef(w2, y)[0, 1], np.corrcoef(w2s, y)[0, 1], w1.std(), w2.std(), y.std()))
        (OUT / "all_integers_insample.txt").write_text("\n".join(out) + "\n")
    else:
        names = sys.argv[2:]
        for fam in names:
            if fam == "zeta12_14":
                import exp33v_ahead_12_14 as ah
                r = ah.rows(4, 14)
                d = np.array([x[0] for x in r])
                le = np.array([x[1] for x in r])
                y = wf.detr(d, le)
                w2 = wf.detr(d, formula2("zeta", d))
                new = (d > 12.0001) & (np.abs(d - 13) > 1e-6)
                if new.sum() < 8:
                    pr("zeta 12 to 14: not enough new points yet (%d)" % int(new.sum()))
                    continue
                cc = float(np.corrcoef(w2[new], y[new])[0, 1])
                pr("zeta, one matrix size, c = 4 to 14 (%d points, %d new above 12): formula 2 on the NEW points: correlation %.3f" % (len(d), int(new.sum()), cc))
            else:
                d, le = data(fam)
                y = wf.detr(d, le)
                w2 = wf.detr(d, formula2(fam, d))
                w1 = wf.detr(d, wf.formula(fam, d))
                cc = float(np.corrcoef(w2, y)[0, 1])
                pr("%s (%d points): formula 2: correlation %.3f   (formula 1: %.3f);  rms formula 2 %.4f, measured %.4f" % (fam, len(d), cc, float(np.corrcoef(w1, y)[0, 1]), w2.std(), y.std()))
            pr("    REGISTERED for formula 2 (at least 0.7 HELD, below 0.4 FAILED)  ->  %s" % ("HELD" if cc >= 0.7 else ("FAILED" if cc < 0.4 else "weak")))
        (OUT / ("all_integers_outcome_%s.txt" % "_".join(names))).write_text("\n".join(out) + "\n")
