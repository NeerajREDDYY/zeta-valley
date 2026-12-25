"""Experiment 33, part 12: the frequency law on two relatives of zeta (Dirichlet characters mod 3 and mod 4).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33k_character_waves.py run chi4 4 9      (scan)
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp33k_character_waves.py analyse          (after)

For a character the natural variable is d = cut-off / conductor (F29.7, F32.22).  The law of F33.6 then says: a prime
power q makes a wave with q - 1/q swings per unit of d, IF the character does not vanish at q.
   chi4 (mod 4): chi(2) = 0, so NO wave at 1.5 (and none at 0.83 = 3/2, 2.1 = 5/2, 3.75 = 4); waves from 3 (2.667), 5, 5/3 (1.067), ...
   chi3 (mod 3): chi(3) = 0, so the wave at 1.5 stays, but NO wave near 0.8 (3/2) and none at 2.667 (3).
   chi12 (mod 12, even; added after chi4 was read): chi(2) = chi(3) = 0, so no wave at 1.5 and none at 2.667; the first
         prime left is 5 (4.8), so the whole wave should be small.  Registered (F33.17): 1.5 below 10%, 2.667 below 10%,
         rms of the wave below 0.03.
Method: one matrix size for each cut-off, N = 2.4 times the last no-weight place (level formula with index 1); on zeta
this single size shows the same waves as the infinite-matrix value (correlation 0.989).  ln eps, cubic trend in d
removed.  Fast certified program (the same as for zeta; it accepts the tables of a character).
Registered thresholds (F33.11, before the scans are run):
   chi4: one wave with the fixed frequency 1.5 explains less than 10% (zeta: about 50%);
   chi3: one wave with the fixed frequency 1.5 explains at least 30%, AND the best single frequency between 0.70 and
         0.90 explains less than 10% (zeta: 30%).
Output: results/exp33/char_waves/<name>.json, results/exp33/char_waves.txt
"""
import json
import math
import sys
import time
from fractions import Fraction
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1] / "results"
OUT = ROOT / "exp33" / "char_waves"
Q = {"chi3": 3, "chi4": 4, "chi12": 12, "chi7": 7, "chi8m": 8, "chi3x": 3, "chi5": 5, "chi8p": 8}
# characters not known to exp30_runs.build_spec: one period of values chi(1..q), parity (1 = odd), index of the level formula
EXTRA = {"chi12": ([1, 0, 0, 0, -1, 0, -1, 0, 0, 0, 1, 0], 0, 0),
         "chi7": ([1, 1, -1, 1, -1, -1, 0], 1, 1),            # odd real character mod 7 (Legendre symbol): chi(2) = +1, chi(3) = -1
         "chi8m": ([1, 0, 1, 0, -1, 0, -1, 0], 1, 1),         # odd real character mod 8 (Kronecker symbol -8): chi(3) = +1, chi(5) = -1
         "chi5": ([1, -1, -1, 1, 0], 0, 0),                    # even real character mod 5: chi(2) = chi(3) = -1
         "chi8p": ([1, 0, -1, 0, -1, 0, 1, 0], 0, 0),          # even real character mod 8 (Kronecker symbol +8): chi(3) = chi(5) = -1
         "chi3x": ([1, -1, 0], 1, 1)}                         # chi3 again through this route (check of the route only)


def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))


def n1_char(d, q, n=1, k=1):
    """Matrix size of the last no-weight place: level offset m = 2 d I(x) - (2n+1)/(4 pi) arcsin(1/x) + r0 = k."""
    c = d * q
    r0 = 0.07
    x = None
    for _ in range(30):
        lo, hi = 1.0001, 1e5
        for _ in range(200):
            mid = math.sqrt(lo * hi)
            if 2 * d * lead(mid) - (2 * n + 1) / (4 * math.pi) * math.asin(1 / mid) + r0 > k:
                lo = mid
            else:
                hi = mid
        x = lo
        r0 = math.atan(math.pi / (2 * math.log(2 * c * x))) / (2 * math.pi)
    return x * 2 * d * math.log(c)


def run(name, d1, d2):
    import exp30_runs as e30
    from zv import ccm
    from zv import ccm_general as cg
    q = Q[name]
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / (name + ".json")
    res = json.load(open(path)) if path.exists() else {}
    dq = Fraction(d1)
    while dq <= Fraction(d2):
        key = str(dq)
        if key not in res:
            d = float(dq)
            cq = dq * q
            if name in EXTRA:
                vals, parity, index = EXTRA[name]
                N = int(round(2.4 * n1_char(d, q, n=index)))
                spec = cg.character_spec(name, vals, parity, q)
                case_ = {"prec": e30.prec_rule(d)}
            else:
                N = int(round(2.4 * n1_char(d, q)))
                case_ = e30.case("F", name, name, float(cq), N, q=q)
                spec = e30.build_spec(case_)
            t0 = time.time()
            got = None
            for bits in (case_["prec"], int(case_["prec"] * 1.5), case_["prec"] * 2):
                try:
                    with ccm.working_precision(bits):
                        tab = cg.general_tables(spec, cq, N)
                        gs = ccm.ground_state_fast(None, N, tab)
                        got = (float(gs["even_eigs"][0].log().mid()), bits)
                    break
                except (ValueError, ZeroDivisionError) as exc:
                    err = str(exc)[:80]
            if got is None:
                res[key] = {"d": d, "N": N, "failed": err}
                print("%s d=%s c=%s N=%d: FAILED (%s)" % (name, dq, cq, N, err), flush=True)
            else:
                res[key] = {"d": d, "cutoff": str(cq), "N": N, "ln_eps": got[0], "bits": got[1], "seconds": time.time() - t0}
                print("%s d=%s c=%s N=%d: ln eps = %.6f (%d bits, %.0f s)" % (name, dq, cq, N, got[0], got[1], time.time() - t0), flush=True)
            path.write_text(json.dumps(res, indent=1))
        dq += Fraction(1, 16)


def analyse():
    out = []

    def pr(s=""):
        print(s, flush=True)
        out.append(s)

    grid = np.arange(0.3, 5.201, 0.01)
    verdicts = {}
    for name in (sys.argv[2:] or ["chi4", "chi3"]):
        path = OUT / (name + ".json")
        if not path.exists():
            continue
        res = json.load(open(path))
        rows = sorted((v["d"], v["ln_eps"]) for v in res.values() if "ln_eps" in v)
        d = np.array([r[0] for r in rows])
        le = np.array([r[1] for r in rows])
        x = (d - d.mean()) / (d.max() - d.min())
        y = le - np.polyval(np.polyfit(x, le, 3), x)

        def expl(f):
            A = np.vstack([np.cos(2 * np.pi * f * d), np.sin(2 * np.pi * f * d), np.ones(len(d))]).T
            co = np.linalg.lstsq(A, y, rcond=None)[0]
            return float(1 - np.var(y - A @ co) / np.var(y))

        pg = np.array([expl(f) for f in grid])
        idx = [i for i in range(1, len(pg) - 1) if pg[i] > pg[i - 1] and pg[i] >= pg[i + 1]]
        idx = sorted(idx, key=lambda i: -pg[i])[:8]
        band = float(pg[(grid >= 0.70) & (grid <= 0.90)].max())
        pr("%s: %d cut-offs, d = %g to %g (failed: %d).  ln eps, cubic trend removed: rms %.4f  (zeta on c = 4 to 10: 0.075)"
           % (name, len(d), d[0], d[-1], sum(1 for v in res.values() if "failed" in v), float(y.std())))
        pr("   one wave with the fixed frequency: 1.5 (prime 2): %.1f%%;  0.8333 (3/2): %.1f%%;  2.667 (3): %.1f%%;  2.1 (5/2): %.1f%%;  1.067 (5/3): %.1f%%;  3.75 (4): %.1f%%;  4.8 (5): %.1f%%"
           % tuple(100 * expl(f) for f in (1.5, 5 / 6, 8 / 3, 2.1, 16 / 15, 3.75, 4.8)))
        pr("   best single frequency between 0.70 and 0.90: %.1f%%" % (100 * band))
        pr("   peaks (frequency per unit of d: share): %s" % ", ".join("%.2f: %.0f%%" % (grid[i], 100 * pg[i]) for i in idx))
        if name == "chi12":
            ok = expl(1.5) < 0.10 and expl(8 / 3) < 0.10 and float(y.std()) < 0.03
            verdicts[name] = "HELD" if ok else "FAILED"
            pr("   REGISTERED (chi12: no wave of the prime 2: %.1f%% (below 10%%);  no wave of the prime 3: %.1f%% (below 10%%);  rms below 0.03: %.4f)  ->  %s"
               % (100 * expl(1.5), 100 * expl(8 / 3), float(y.std()), verdicts[name]))
        elif name == "chi4":
            verdicts[name] = "HELD" if expl(1.5) < 0.10 else "FAILED"
            pr("   REGISTERED (chi4: the wave of the prime 2 is absent, below 10%%): %.1f%%  ->  %s" % (100 * expl(1.5), verdicts[name]))
        else:
            ok = expl(1.5) >= 0.30 and band < 0.10
            verdicts[name] = "HELD" if ok else "FAILED"
            pr("   REGISTERED (chi3: the wave of the prime 2 stays, at least 30%%: %.1f%%;  no wave between 0.70 and 0.90, below 10%%: %.1f%%)  ->  %s"
               % (100 * expl(1.5), 100 * band, verdicts[name]))
        pr("")
    (ROOT / "exp33" / ("char_waves%s.txt" % ("_" + "_".join(sys.argv[2:]) if sys.argv[2:] else ""))).write_text("\n".join(out) + "\n")


if __name__ == "__main__":
    if sys.argv[1] == "run":
        run(sys.argv[2], sys.argv[3], sys.argv[4])
    else:
        analyse()
