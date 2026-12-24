"""T4 (i): parameter-free check of the complete zero-error law (report, step B8):

    (t_k - g_k) t_k xihat'(t_k)^2 / eps  =  J_k + (2 t_k^2 / eps) sum_{j>0, j != k} e_j^2 / (g_j^2 - t_k^2)

with e_j = xihat(g_j) and J_k = 1 + <t^2>/t_k^2 + <t^4>/t_k^4 + <t^6>/t_k^6 (moments of xihat^2).
Left side: measured from the zeros of the ground state. Right side: computed from the values of xihat
at the first 3000 zeta zeros. Nothing is fitted.
"""
import json
import sys

import mpmath as mp
from flint import acb, arb, ctx

HERE = "results/exp24/theory_helper"
ZEROS = "data/zeros_3000.txt"
zeros = [line.split()[1] for line in open(ZEROS) if line.strip() and not line.startswith("#")]


def refine_zero(gstr, digits):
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
            t = (t - X(t) / ((X(t + h) - X(t - h)) / (2 * h))).mid()
            acc *= 2
        return mp.mpf(t.str(digits + 15, radius=False))
    finally:
        ctx.prec = old


for c, N, ks in ((5, 240, (1, 3, 5, 7, 8)), (8, 240, (1, 5, 10, 15, 19, 21)), (13, 240, (1, 10, 20, 30, 40, 46, 48))):
    d = json.load(open(HERE + "/extraN_c%d_N%d.json" % (c, N)))
    digits = max(len(x) for x in d["xi"][:3]) - 5
    mp.mp.dps = digits
    xi = [mp.mpf(x) for x in d["xi"]]
    eps = mp.mpf(d["smallest_eigenvalue"])
    L = mp.log(c)
    ssq = xi[0] ** 2 + 2 * sum(x * x for x in xi[1:])
    nrm = mp.sqrt(L * ssq)
    tn2 = [(2 * mp.pi * n / L) ** 2 for n in range(len(xi))]
    mom = [2 * sum(tn2[n] ** m * xi[n] ** 2 for n in range(1, len(xi))) / ssq for m in (1, 2, 3)]

    def S(z):
        tot = xi[0] / z
        z2 = z * z
        for n in range(1, len(xi)):
            tot += xi[n] * 2 * z / (z2 - tn2[n])
        return tot

    def xihat(z):
        return 2 * mp.sin(z * L / 2) * S(z) / nrm

    e2 = [xihat(mp.mpf(g)) ** 2 for g in zeros]
    print("c = %d  N = %d   2 sum_j e_j^2 / eps = %s (first 3000 zeros)" % (c, N, mp.nstr(2 * sum(e2) / eps, 6)))
    print("     k      g_k      s     left side (measured)   right side (computed)   J_k part   sum part")
    for k in ks:
        g = refine_zero(zeros[k - 1], digits)
        gap = 2 * mp.pi / mp.log(g / (2 * mp.pi))
        z = g
        h = gap * mp.mpf(10) ** -15
        for _ in range(5):
            z = z - S(z) / ((S(z + h) - S(z - h)) / (2 * h))
        dx = (xihat(z + h) - xihat(z - h)) / (2 * h)
        left = (z - g) * z * dx * dx / eps
        J = 1 + mom[0] / z ** 2 + mom[1] / z ** 4 + mom[2] / z ** 6
        ssum = (2 * z * z / eps) * sum(e2[j] / (mp.mpf(zeros[j]) ** 2 - z * z) for j in range(len(zeros)) if j != k - 1)
        print("   %3d  %8.3f  %6.3f      %.5f               %.5f              %.5f    %.5f" % (
            k, float(g), float(g) / c, float(left), float(J + ssum), float(J), float(ssum)))
