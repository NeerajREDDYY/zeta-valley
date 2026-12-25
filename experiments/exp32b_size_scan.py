"""Experiment 32, part 2: the lowest state at many matrix sizes (a fine scan in N at small cut-offs).

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp32b_size_scan.py run 8 80 600 20
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp32b_size_scan.py table 8 13

"run c first last step": computes the certified lowest state for N = first, first+step, ..., last
(1024 bits, one after the other, with the program of experiment 25) and stores each in
results/exp32/scan/c<c>_N<N>.json.  Small jobs only: N <= 720 needs less than 2 GB.
"table c ...": for every stored size prints ln eps, the extra factor at s = 1 (delta_A) and the
drift delta_A(8)/delta_A(1), and the change from one size to the next.
Output of "table": results/exp32/size_scan_c<c>.txt
"""
import json
import math
import sys
from pathlib import Path

import mpmath as mp

ROOT = Path(__file__).resolve().parents[1] / "results"
SCAN = ROOT / "exp32" / "scan"


def run(c, first, last, step):
    import exp25_runs as r
    r.OUT = SCAN
    for N in range(first, last + 1, step):
        need = r.estimate_gb(N, 1024)
        if need > 2.0:
            print("c=%d N=%d: not run (estimate %.1f GB, this scan stays below 2 GB)" % (c, N, need), flush=True)
            continue
        c_, N_, prec, sec, what = r.one((c, N, 1024))
        print("c=%d N=%d prec=%d: %s in %.0f s" % (c_, N_, prec, what, sec), flush=True)


def table(c):
    sys.path.insert(0, str(ROOT / "exp25_theory"))
    from common import Xi
    mp.mp.dps = 60
    Xi0 = Xi(0)
    guess = ROOT / "exp24" / "theory_helper" / ("t3_c%d.json" % c)
    rows = {}
    if guess.exists():                      # the prolate guess is stored for c = 5, 8, 13, 20, 30, 40, 50 only
        T = json.load(open(guess))
        sub = T["sub"]
        rows = {r["j"] // sub: r for r in T["rows"] if r["j"] % sub == 0}
        B0 = mp.mpf(rows[0]["B_re"])
    L = mp.log(c)

    def fA(s):
        return -math.log(math.cos(math.asin(s / (4 * math.pi)) / 2))

    def delta(xs, S):
        j = int(round(S * c * float(L) / (2 * math.pi)))
        if j not in rows or j >= len(xs):
            return float("nan")
        t = 2 * mp.pi * j / L
        X = Xi(t) / Xi0
        gm = (-1) ** j * mp.mpf(xs[j]) / mp.mpf(xs[0]) / X
        gB = mp.mpf(rows[j]["B_re"]) / B0 / X
        return float(mp.log(gm / gB)) / fA(float(t) / c)

    Nstar = 2 * c * math.log(c)
    out = ["c = %d   N* = 2 c ln c = %.1f   c^2 ln c = %.0f   (stored sizes in results/exp32/scan; nan = no stored guess)"
           % (c, Nstar, c * c * math.log(c)),
           "    N      u       ln eps        step        delta_A(1)    step      delta_A(8)/delta_A(1)"]
    prev = None
    store = []
    for p in sorted(SCAN.glob("c%d_N*.json" % c), key=lambda q: int(q.stem.split("_N")[1])):
        d = json.load(open(p))
        N = d["N"]
        le = float(mp.log(mp.mpf(d["smallest_eigenvalue"])))
        d1, d8 = delta(d["xi"], 1.0), delta(d["xi"], 8.0)
        s = "%5d  %6.2f  %12.6f" % (N, N / Nstar, le)
        s += ("   %+9.6f" % (le - prev[0])) if prev else "            "
        s += "     %8.5f" % d1
        s += ("   %+8.5f" % (d1 - prev[1])) if prev else "           "
        s += "       %7.4f" % (d8 / d1 if d1 == d1 and d1 else float("nan"))
        out.append(s)
        prev = (le, d1)
        store.append({"N": N, "ln_eps": le, "delta_A_s1": d1, "delta_A_s8": d8, "certified_simple_even": d.get("simple_even")})
    text = "\n".join(out) + "\n"
    print(text)
    (ROOT / "exp32" / ("size_scan_c%d.txt" % c)).write_text(text)
    (ROOT / "exp32" / ("size_scan_c%d.json" % c)).write_text(json.dumps(store, indent=1))


if sys.argv[1] == "run":
    run(*(int(a) for a in sys.argv[2:6]))
else:
    for a in sys.argv[2:]:
        table(int(a))
