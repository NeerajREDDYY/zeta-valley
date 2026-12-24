"""T4 (i), test of the zero-error law derived in the report:

    t_k - g_k  =  eps / ( kappa0 * t_k * xihat'(t_k)^2 )         (W << t_k << 4 pi c)

where g_k is a zeta zero, t_k the nearby zero of xihat(z) = 2 sin(z L/2) S(z) / sqrt(L sum xi_n^2)
(transform of the unit-norm ground state), eps the smallest eigenvalue, and kappa0 the constant in
QW(f, f) = kappa0 * sum over zeros |fhat(g)|^2.

Prints C_k = (t_k - g_k) t_k xihat'(t_k)^2 / eps  (law: constant = 1/kappa0),
and, for small cut-offs, kappa0 from the sum over the first 3000 zeros:  eps / (2 sum_k xihat(g_k)^2).
"""
import json
import math
import sys

import mpmath as mp
from flint import acb, arb, ctx

HERE = "results/exp24/theory_helper"
ZEROS = "data/zeros_3000.txt"
zeros = [line.split()[1] for line in open(ZEROS) if line.strip() and not line.startswith("#")]



def refine_zero(gstr, digits):
    """Zeta zero to `digits` digits: Newton steps on Xi(t) = xi(1/2 + i t) with python-flint."""
    old = ctx.prec
    ctx.prec = int(3.33 * (2 * digits + 60)) + int(1.5 * float(gstr))
    try:
        def X(t):
            s_ = acb(arb("0.5"), t)
            return (s_ * (s_ - 1) / 2 * (-(s_ / 2) * arb.pi().log()).exp() * (s_ / 2).gamma() * s_.zeta()).real
        t = arb(gstr)
        h = arb(10) ** (-digits)
        acc = 30
        while acc < digits + 10:
            f = X(t)
            fp = (X(t + h) - X(t - h)) / (2 * h)
            t = (t - f / fp).mid()
            acc *= 2
        return mp.mpf(t.str(digits + 15, radius=False))
    finally:
        ctx.prec = old


jobs = [(5, 240), (8, 240), (13, 240), (20, 240), (30, 280), (40, 400), (50, 520)]
if len(sys.argv) > 1:
    jobs = [tuple(int(v) for v in a.split(":")) for a in sys.argv[1:]]
out = {}
for c, N in jobs:
    try:
        d = json.load(open(HERE + "/extraN_c%d_N%d.json" % (c, N)))
    except FileNotFoundError:
        print("c = %d: file missing" % c)
        continue
    digits = max(len(x) for x in d["xi"][:3]) - 5
    mp.mp.dps = digits
    xi = [mp.mpf(x) for x in d["xi"]]
    eps = mp.mpf(d["smallest_eigenvalue"])
    L = mp.log(c)
    nrm = mp.sqrt(L * (xi[0] ** 2 + 2 * sum(x * x for x in xi[1:])))
    tn2 = [(2 * mp.pi * n / L) ** 2 for n in range(len(xi))]

    def S(z):
        tot = xi[0] / z
        z2 = z * z
        for n in range(1, len(xi)):
            tot += xi[n] * 2 * z / (z2 - tn2[n])
        return tot

    def xihat(z):
        return 2 * mp.sin(z * L / 2) * S(z) / nrm

    need_refine = float(mp.log10(eps)) < -24
    t2 = sum(tn2[n] * xi[n] ** 2 for n in range(1, len(xi))) * 2 / (xi[0] ** 2 + 2 * sum(x * x for x in xi[1:]))
    print("c = %d  N = %d  eps = %s   <t^2> = %s" % (c, N, mp.nstr(eps, 8), mp.nstr(t2, 8)))
    print("     k     g_k       s=g/c    log10(t_k - g_k)   sign    C_k = (t_k-g_k) t_k xihat'^2 / eps     C_k / (1 + <t^2>/g^2)")
    rows = []
    kmax = len([g for g in zeros if float(g) < 4 * math.pi * c])
    show = sorted(set([0, 1, 2, 4, 9, 19, 49, 99, 149, 199, 249, 299, 349] + list(range(0, kmax, max(1, kmax // 12)))))
    for k in range(kmax):
        g = refine_zero(zeros[k], digits) if need_refine else mp.mpf(zeros[k])
        gap = 2 * mp.pi / mp.log(g / (2 * mp.pi))
        z = g
        ok = True
        for _ in range(4):
            h = gap * mp.mpf(10) ** -15
            f0 = S(z)
            df = (S(z + h) - S(z - h)) / (2 * h)
            step = f0 / df
            if abs(step) > gap / 4:
                ok = False
                break
            z = z - step
        if not ok or abs(z - g) > mp.mpf("0.001") * gap:
            break
        h = gap * mp.mpf(10) ** -15
        dx = (xihat(z + h) - xihat(z - h)) / (2 * h)
        C = (z - g) * z * dx * dx / eps
        rows.append((k + 1, float(g), float(mp.log10(abs(z - g))), int(mp.sign(z - g)), float(C)))
        if k in show:
            print("  %4d  %9.3f  %7.3f   %10.2f        %+d      %.5f      %.5f" % (k + 1, float(g), float(g) / c,
                                                                     float(mp.log10(abs(z - g))), int(mp.sign(z - g)), float(C),
                                                                     float(C / (1 + t2 / g ** 2))))
    out[c] = rows
    Cs = [r[4] for r in rows]
    mid = [r[4] for r in rows if 3.0 < r[1] / c < 9.0 or (c <= 8 and r[1] > 20)]
    print("  zeros used: %d (error below 0.001 gap), up to height %.1f; C_k: first %.4f, min %.4f, max %.4f" % (
        len(rows), rows[-1][1], Cs[0], min(Cs), max(Cs)))
    if c <= 13:
        tot = mp.mpf(0)
        part = {}
        for k, gz in enumerate(zeros):
            g = mp.mpf(gz)
            tot += 2 * xihat(g) ** 2
            if k + 1 in (len(rows), 500, 1000, 2000, 3000):
                part[k + 1] = tot
        print("  eps / (2 sum_{k<=K} xihat(g_k)^2):  " + "  ".join("K=%d: %.5f" % (K, float(eps / v)) for K, v in part.items()))
json.dump(out, open(HERE + "/t4_zero_law.json", "w"))
