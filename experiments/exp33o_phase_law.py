"""Experiment 33, part 15: the PHASE and the SIZE of each wave, from the same model that gave the frequency law.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33o_phase_law.py predict            (no measured value is read)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33o_phase_law.py measure [names]    (after registration)

Model (F33.4, F33.6): rho/trend = P = sum over zeros of w 2 sin^2(pi d).  To first order in the wobble of the zeros
made by a prime power q, stationary phase at the height x* = (q + 1/q)/2 gives one wave in d = cut-off/conductor:

    wave_q(d) = chi(q) * amp_q(d) * cos( 2 pi [ d (q - 1/q) + phi_q ] ),
    phi_q     = -C + (C + 1/4) (2/pi) arcsin(1/x*) - r0 - 1/8,
    amp_q(d)  = (1/sqrt(q)) * (sqrt(2)/pi) / ( sqrt(d) * x* * (x*^2 - 1)^(1/4) )        (for a prime; a power p^m has 1/(m p^(m/2))),

with C = the constant of the smooth zero count (7/8 zeta, 1/8 odd character, -1/8 even character; (2n+1)/8 = C + 1/4
is the index n of the level formula F29.7) and r0 = atan(pi / (2 ln(2 c x*))) / (2 pi) (F29.7), taken at the middle of
the scan.  A character value chi(q) = -1 turns the wave upside down (phase + 1/2).  Nothing is fitted.
Measured: ln eps at one matrix size, cubic trend removed, one wave with the FIXED frequency q - 1/q fitted as
R cos(2 pi (f d + phi)); phi in cycles.
Output: results/exp33/phase_law_prediction.json, results/exp33/phase_law.txt
"""
import json
import math
import sys
from pathlib import Path

import numpy as np

import exp33n_second_wave as sw

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "exp33"

# family: (conductor, C, values chi(1..q) or None for zeta, scan range in d)
FAM = {
    "zeta": (1, 7 / 8, None, (4.0, 10.0)),
    "chi3": (3, 1 / 8, [1, -1, 0], (4.0, 9.0)),
    "chi4": (4, 1 / 8, [1, 0, -1, 0], (4.0, 9.0)),
    "chi7": (7, 1 / 8, [1, 1, -1, 1, -1, -1, 0], (4.0, 9.0)),
    "chi8m": (8, 1 / 8, [1, 0, 1, 0, -1, 0, -1, 0], (4.0, 9.0)),
    "chi12": (12, -1 / 8, [1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1, 0], (4.0, 9.0)),
    "chi5": (5, -1 / 8, [1, -1, -1, 1, 0], (4.0, 9.0)),                    # even, mod 5 (added for F33.24)
    "chi8p": (8, -1 / 8, [1, 0, -1, 0, -1, 0, 1, 0], (4.0, 9.0)),           # even, mod 8, Kronecker symbol of +8 (added for F33.24)
}
# the registered waves: family -> prime power q
MAIN = {"zeta": 2, "chi3": 2, "chi4": 3, "chi7": 2, "chi8m": 3, "chi12": 5, "chi5": 2, "chi8p": 3}
PRIMES = {2: (2, 1), 3: (3, 1), 4: (2, 2), 5: (5, 1), 7: (7, 1), 8: (2, 3), 9: (3, 2)}


def chi(fam, q):
    vals = FAM[fam][2]
    return 1 if vals is None else vals[(q - 1) % len(vals)]


def predict(fam, q):
    cond, C, vals, (d1, d2) = FAM[fam]
    p, m = PRIMES[q]
    xs = (q + 1 / q) / 2
    dmid = 0.5 * (d1 + d2)
    r0 = math.atan(math.pi / (2 * math.log(2 * cond * dmid * xs))) / (2 * math.pi)
    phi = -C + (C + 0.25) * (2 / math.pi) * math.asin(1 / xs) - r0 - 0.125
    sign = chi(fam, q)
    if sign < 0:
        phi += 0.5
    a = 1 / (m * p ** (m / 2.0))
    deff = (0.5 * (math.sqrt(d1) + math.sqrt(d2))) ** 2            # amplitude goes like 1/sqrt(d); rms over the scan
    mean_inv = math.log(d2 / d1) / (d2 - d1)                      # mean of 1/d over the scan
    amp_rms = a * (math.sqrt(2) / math.pi) / (xs * (xs * xs - 1) ** 0.25) * math.sqrt(mean_inv) / math.sqrt(2)
    return {"family": fam, "q": q, "frequency": q - 1 / q, "chi": sign, "phase": phi % 1.0, "rms_model": amp_rms, "r0": r0}


def measure(fam, q):
    rows = sw.zeta_rows(*FAM[fam][3]) if fam == "zeta" else sw.char_rows(fam)
    d = np.array([r[0] for r in rows])
    le = np.array([r[1] for r in rows])
    x = (d - d.mean()) / (d.max() - d.min())
    y = le - np.polyval(np.polyfit(x, le, 3), x)
    f = q - 1 / q
    A = np.vstack([np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d), np.ones(len(d))]).T
    co = np.linalg.lstsq(A, y, rcond=None)[0]
    share = float(1 - np.var(y - A @ co) / np.var(y))
    phi = (math.atan2(-co[1], co[0]) / (2 * math.pi)) % 1.0
    return {"points": len(d), "share": share, "phase": phi, "rms_wave": float(math.hypot(co[0], co[1]) / math.sqrt(2)), "rms_all": float(y.std())}


def cyc(a):
    return (a + 0.5) % 1.0 - 0.5


if __name__ == "__main__":
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    if sys.argv[1] == "predict":
        pred = {}
        pr("Predicted phase (cycles, in R cos(2 pi (f d + phase))) and size (rms of the wave in ln eps) of each main wave.  Nothing fitted.")
        for fam, q in MAIN.items():
            p = predict(fam, q)
            pred[fam] = p
            pr("   %-6s prime %d: frequency %.4f, chi(q) = %+d, phase %.3f, model rms %.4f (0.70 x model: %.4f);  highest points near d = %s"
               % (fam, q, p["frequency"], p["chi"], p["phase"], p["rms_model"], 0.7 * p["rms_model"],
                  ", ".join("%.2f" % ((k - p["phase"]) / p["frequency"]) for k in range(int(4 * p["frequency"]) + 2, int(4 * p["frequency"]) + 6))))
        pr("   other single waves (not registered):")
        for fam, qs in (("zeta", (3, 4, 5)), ("chi3", (4, 5, 7)), ("chi4", (5, 7, 9)), ("chi7", (3, 4, 5)), ("chi8m", (5, 7, 9)), ("chi12", (7,)),
                        ("chi5", (3, 4, 7)), ("chi8p", (5, 7, 9))):
            for q in qs:
                if chi(fam, q):
                    p = predict(fam, q)
                    pred["%s_q%d" % (fam, q)] = p
                    pr("      %-6s q = %d: frequency %.4f, chi = %+d, phase %.3f, model rms %.4f" % (fam, q, p["frequency"], p["chi"], p["phase"], p["rms_model"]))
        (OUT / "phase_law_prediction.json").write_text(json.dumps(pred, indent=1))
    else:
        pred = json.load(open(OUT / "phase_law_prediction.json"))
        names = sys.argv[2:] or ["zeta", "chi3", "chi4"]
        res = {}
        for fam in names:
            if fam != "zeta" and not (OUT / "char_waves" / (fam + ".json")).exists():
                continue
            p = pred[fam]
            m = measure(fam, p["q"])
            dphi = cyc(m["phase"] - p["phase"])
            ratio = m["rms_wave"] / p["rms_model"]
            verdict = "HELD" if abs(dphi) <= 0.125 else ("FAILED" if abs(dphi) > 0.25 else "weak")
            pr("%-6s prime %d (frequency %.4f, %d points, the wave explains %.1f%%):" % (fam, p["q"], p["frequency"], m["points"], 100 * m["share"]))
            pr("    phase: predicted %.3f, measured %.3f, difference %+.3f cycles  ->  %s%s"
               % (p["phase"], m["phase"], dphi, verdict, "   (zeta: NOT a blind test, its high points were seen before)" if fam == "zeta" else ""))
            pr("    size (rms): model %.4f, measured %.4f, measured/model %.2f" % (p["rms_model"], m["rms_wave"], ratio))
            res[fam] = dict(m, predicted_phase=p["phase"], difference=dphi, verdict=verdict, size_ratio=ratio)
            for key, p2 in pred.items():
                if key.startswith(fam + "_q"):
                    m2 = measure(fam, p2["q"])
                    pr("       not registered, q = %d (%.3f, explains %.1f%%): phase predicted %.3f, measured %.3f (%+.3f); size measured/model %.2f"
                       % (p2["q"], p2["frequency"], 100 * m2["share"], p2["phase"], m2["phase"], cyc(m2["phase"] - p2["phase"]), m2["rms_wave"] / p2["rms_model"]))
                    res[key] = dict(m2, predicted_phase=p2["phase"], difference=cyc(m2["phase"] - p2["phase"]), size_ratio=m2["rms_wave"] / p2["rms_model"])
        tag = "_".join(names)
        (OUT / ("phase_law_%s.json" % tag)).write_text(json.dumps(res, indent=1))
        (OUT / ("phase_law_%s.txt" % tag)).write_text("\n".join(out) + "\n")
