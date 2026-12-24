"""T3 comparison: measured G_c(t_j) (Weil ground state) against the prolate guess (models A and B)
and against the asymptotic formula
    ln G = c F(s) + f1(s),  F = 2 pi (cos p - 1 + p sin p),  f1 = -(9/2) ln cos(p/2) - (1/2) ln cos p,
    sin p = s/(4 pi) = t/(4 pi c).
"""
import json
import math
import sys

import mpmath as mp

sys.path.insert(0, "results/exp24/theory_helper")
from common import HERE, Xi, load_runs

mp.mp.dps = 60
runs = load_runs()
Xi0 = Xi(0)


def F(s):
    u = s / (4 * math.pi)
    if u >= 1:
        return float("nan")
    p = math.asin(u)
    return 2 * math.pi * (math.cos(p) - 1 + p * math.sin(p))


def f1(s, n=4):
    u = s / (4 * math.pi)
    if u >= 1:
        return float("nan")
    p = math.asin(u)
    return -(n + 0.5) * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))


cs = [int(x) for x in sys.argv[1:]] or [5, 8, 13, 20, 30, 40, 50]
summary = {}
for c in cs:
    T = json.load(open(HERE / ("t3_c%d.json" % c)))
    sub = T["sub"]
    rows = T["rows"]
    N = max(runs[c])
    d = runs[c][N]
    xi, L, eps = d["xi"], d["L"], d["eps"]
    A0 = mp.mpf(rows[0]["A_re"]); B0 = mp.mpf(rows[0]["B_re"])
    print("=" * 110)
    print("c = %d  N = %d  eps = %s   delta_4 = %s   eps/delta_4 = %.3f   y4(1)/y4(0) = %s  h(0)/h(1) = %.3e" % (
        c, N, mp.nstr(eps, 6), mp.nstr(mp.mpf(T["delta4"]), 6), float(eps / mp.mpf(T["delta4"])),
        mp.nstr(mp.mpf(T["y4_at_1"]), 4), float(mp.mpf(T["h_at_0"]) / mp.mpf(T["h_at_1"]))))
    print("    j      t       s    lnG_meas   lnG_B     lnG_A   | meas-B     B-A     | meas - cF   B - cF    f1(s)  | sgn m/B/A  |ImB/ReB|")
    recs = []
    for r in rows:
        if r["j"] % sub or r["j"] == 0:
            continue
        j = r["j"] // sub
        if j > N:
            break
        t = mp.mpf(r["t"])
        X = Xi(2 * mp.pi * j / L) / Xi0
        gm = ((-1) ** j * xi[j] / xi[0]) / X
        gB = (mp.mpf(r["B_re"]) / B0) / X
        gA = (mp.mpf(r["A_re"]) / A0) / X
        s = float(t) / c
        rec = dict(j=j, t=float(t), s=s, lm=float(mp.log(abs(gm))), lB=float(mp.log(abs(gB))),
                   lA=float(mp.log(abs(gA))), sm=int(mp.sign(gm)), sB=int(mp.sign(gB)), sA=int(mp.sign(gA)),
                   relm=float(mp.log10(abs(gm / gB - 1) + mp.mpf(10) ** -70)),
                   imB=float(abs(mp.mpf(r["B_im"]) / mp.mpf(r["B_re"]))))
        recs.append(rec)
    summary[c] = recs
    # print a thinned table
    step = max(1, len(recs) // 60)
    for i, rec in enumerate(recs):
        near = 10.5 < rec["s"] < 13.5
        if i % step and not (near and i % max(1, step // 4) == 0):
            continue
        cF = c * F(rec["s"])
        print("%5d %7.2f %7.3f %9.4f %9.4f %9.4f | %9.2e %9.2e | %8.4f %8.4f %8.4f |  %+d %+d %+d   %.1e   log10|Gm/GB-1|=%.1f" % (
            rec["j"], rec["t"], rec["s"], rec["lm"], rec["lB"], rec["lA"], rec["lm"] - rec["lB"], rec["lB"] - rec["lA"],
            rec["lm"] - cF, rec["lB"] - cF, f1(rec["s"]), rec["sm"], rec["sB"], rec["sA"], rec["imB"], rec["relm"]))
    def first_neg(key):
        for rec in recs:
            if rec[key] < 0:
                return rec["s"], rec["t"]
        return float("nan"), float("nan")
    print("first ring mode with negative sign: measured s=%.3f (t=%.1f) | model B s=%.3f (t=%.1f) | model A s=%.3f (t=%.1f)   [4 pi = 12.566]" % (
        first_neg("sm") + first_neg("sB") + first_neg("sA")))
    # sign changes on the fine grid for A and B
    for key in ("A_re", "B_re"):
        prev = None
        ch = []
        for r in rows[1:]:
            X = Xi(mp.mpf(r["t"]))
            sg = mp.sign(mp.mpf(r[key])) * mp.sign(X) * (mp.sign(A0) if key == "A_re" else mp.sign(B0))
            if prev is not None and sg != prev:
                ch.append(r["t"] / c)
            prev = sg
        print("fine grid (step 1/%d of a ring step): first sign changes of G_%s at s = %s" % (
            sub, key[0], ", ".join("%.3f" % v for v in ch[:6])))
json.dump(summary, open(HERE / "t3_compare.json", "w"))
