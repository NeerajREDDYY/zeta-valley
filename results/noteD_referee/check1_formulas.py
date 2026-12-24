"""Referee check 1 for noteD: closed forms, series, identity (ii), constants 16 K_2 and <t^2>,
Xi'(gamma_1), first-zero constants, the Osman / Groskin comparison. mpmath only, small."""
import mpmath as mp

mp.mp.dps = 40
pi = mp.pi


def g(x):
    return 2 * pi * (x * mp.asin(x) + mp.sqrt(1 - x * x) - 1)


def f1(x, n=4):
    p = mp.asin(x)
    return -(n + mp.mpf(1) / 2) * mp.log(mp.cos(p / 2)) - mp.log(mp.cos(p)) / 2


def H2(v):
    return pi * (mp.sqrt(4 - v * v) - v * mp.acos(v / 2))


print("== g: series, g(1), identity (ii), f1 series")
print("g(1) - (pi^2 - 2 pi) =", mp.nstr(g(mp.mpf(1)) - (pi ** 2 - 2 * pi), 5))
ser = mp.taylor(g, 0, 8)
print("Taylor coefficients of g at 0 (x^2, x^4, x^6, x^8), divided by pi:",
      [mp.nstr(ser[k] / pi, 12) for k in (2, 4, 6, 8)], " expected 1, 1/12, 1/40, (next)")
print("1/12 =", mp.nstr(mp.mpf(1) / 12, 12), " 1/40 =", mp.nstr(mp.mpf(1) / 40, 12))
for x in (mp.mpf("0.1"), mp.mpf("0.5"), mp.mpf("0.9"), mp.mpf("0.999")):
    lhs = 4 * pi + 2 * g(x) - 2 * pi ** 2 * x
    print("x = %s: 4pi+2g-2pi^2 x - 2H2(2x) = %s ; - 4pi(sqrt(1-x^2) - x acos x) = %s ; g - (H2(2x)-H2(0)+pi^2 x) = %s" % (
        x, mp.nstr(lhs - 2 * H2(2 * x), 5), mp.nstr(lhs - 4 * pi * (mp.sqrt(1 - x * x) - x * mp.acos(x)), 5),
        mp.nstr(g(x) - (H2(2 * x) - H2(0) + pi ** 2 * x), 5)))
print("H2(0) - 2 pi =", mp.nstr(H2(0) - 2 * pi, 5), "  H2(2) =", mp.nstr(H2(2), 5))
serf = mp.taylor(f1, 0, 4)
print("f1 Taylor: x^2 coefficient =", mp.nstr(serf[2], 12), " (13/16 = 0.8125);  x^4 coefficient =", mp.nstr(serf[4], 8))
print("1/(16 pi) =", mp.nstr(1 / (16 * pi), 8), "  1/(3072 pi^3) =", mp.nstr(1 / (3072 * pi ** 3), 8))
print("edge: sin th - th cos th ~ th^3/3: at th = 0.05:", mp.nstr((mp.sin(0.05) - 0.05 * mp.cos(0.05)) / (mp.mpf(0.05) ** 3 / 3), 8))
print("(2 pi)^(1/3) (3 * 2.3)^(2/3) =", mp.nstr((2 * pi) ** (mp.mpf(1) / 3) * (3 * mp.mpf("2.3")) ** (mp.mpf(2) / 3), 6))
print("g values of Table 1 (x = 0.3, 0.5, 0.7, 0.8, 0.9, 0.95):", [mp.nstr(g(mp.mpf(x)), 6) for x in ("0.3", "0.5", "0.7", "0.8", "0.9", "0.95")])
print("f1 of Table 2 at t/c = 1, 2, 4, 6, 8, 10:", [mp.nstr(f1(mp.mpf(s) / (4 * pi)), 4) for s in (1, 2, 4, 6, 8, 10)],
      " x:", [mp.nstr(mp.mpf(s) / (4 * pi), 3) for s in (1, 2, 4, 6, 8, 10)])
print("c g(x) at t/c = 10 for c = 50:", mp.nstr(50 * g(10 / (4 * pi)), 8))


def Xi(t):
    s = mp.mpf(1) / 2 + 1j * mp.mpf(t)
    return mp.re(s * (s - 1) / 2 * pi ** (-s / 2) * mp.gamma(s / 2) * mp.zeta(s))


print("\n== constants of Riemann's k")
mp.mp.dps = 25
I0 = 2 * mp.quad(lambda t: Xi(t) ** 2, mp.linspace(0, 120, 25))
I2 = 2 * mp.quad(lambda t: t * t * Xi(t) ** 2, mp.linspace(0, 120, 25))
print("(1/2pi) int Xi^2 dt =", mp.nstr(I0 / (2 * pi), 10), "  (note: 16 K_2 = 0.31975181)")
print("K_2 = that / 16 =", mp.nstr(I0 / (32 * pi), 10))
print("<t^2> = int t^2 Xi^2 / int Xi^2 =", mp.nstr(I2 / I0, 10))
print("Xi(0) =", mp.nstr(Xi(0), 12))


def kR(u):
    return mp.sqrt(u) * mp.nsum(lambda n: (pi / 2) * (n * u) ** 2 * (2 * pi * (n * u) ** 2 - 3) * mp.exp(-pi * (n * u) ** 2), [1, mp.inf])


K2 = 2 * mp.quad(lambda u: kR(u) ** 2 / u, [1, 1.5, 2, 3, 6])
print("K_2 from int k^2 d*u (2 x int_1^inf, k(1/u) = k(u)) =", mp.nstr(K2, 10), "  16 K_2 =", mp.nstr(16 * K2, 10))
print("check k(1/u) = k(u) at u = 1.3:", mp.nstr(kR(mp.mpf("1.3")) - kR(1 / mp.mpf("1.3")), 5))
print("check int k u^{-it} d*u = Xi(t)/4 at t = 3:",
      mp.nstr(2 * mp.quad(lambda u: kR(u) * mp.cos(3 * mp.log(u)) / u, [1, 1.5, 2, 3, 6]) - Xi(3) / 4, 5))
# M[h](w) against the closed form at w = 0.5 + 2i
w = mp.mpf(1) / 2 + 2j
Mh = mp.quad(lambda u: (pi / 2) * u ** 2 * (2 * pi * u ** 2 - 3) * mp.exp(-pi * u ** 2) * u ** (w - 1), [0, 1, 2, 6])
print("M[h](w) - (1/4)(w(w-1)/2) pi^{-w/2} Gamma(w/2) at w = 1/2+2i:",
      mp.nstr(Mh - (w * (w - 1) / 2) * pi ** (-w / 2) * mp.gamma(w / 2) / 4, 5))

print("\n== first zero: Xi'(gamma_1), constants, Osman / Groskin")
mp.mp.dps = 30
g1 = mp.im(mp.zetazero(1))
dXi = mp.diff(Xi, g1)
K16 = I0 / (2 * pi)
T2 = I2 / I0
C0 = 1 + T2 / g1 ** 2
print("gamma_1 =", mp.nstr(g1, 12), " Xi'(gamma_1) =", mp.nstr(dXi, 10), " 1 + <t^2>/gamma_1^2 =", mp.nstr(C0, 8))
lim = K16 * C0 / (g1 * dXi ** 2)
print("limit c -> infinity of the law at the first zero (C = 1 + <t^2>/g1^2):", mp.nstr(lim, 7))
print("the same with C = 1 (no J_k correction):", mp.nstr(K16 / (g1 * dXi ** 2), 7))


def law(c, C=None, norm=False):
    x = g1 / (4 * pi * c)
    C = C0 if C is None else C
    v = K16 * C / (g1 * dXi ** 2 * mp.exp(2 * c * g(x) + 2 * f1(x)))
    if norm:
        v *= 1 + T2 / (8 * pi * c)
    return v


osman = {13: 7005.193, 17: 8052.033, 19: 8441.326, 23: 9097.646}
ours28 = {13: 6992.37, 17: 8041.67, 19: 8431.55, 23: 9087.93}
for c, v in osman.items():
    l = law(c)
    print("c = %d: law (C0) = %s  = %.3f of Osman %s ; with norm factor (1+<t^2>/(8 pi c)) (F26.3): %s ; F28.6 own value %s" % (
        c, mp.nstr(l, 6), float(l / v), v, mp.nstr(law(c, norm=True), 6), ours28[c]))
for c in (50, 67, 100, 250, 256):
    print("c = %d: law (C0) = %s ; with C = 1.063: %s ; with C0 and norm factor: %s" % (
        c, mp.nstr(law(c), 6), mp.nstr(law(c, mp.mpf("1.063")), 6), mp.nstr(law(c, norm=True), 6)))
print("16 K_2 x 1.0627 =", mp.nstr(K16 * mp.mpf("1.0627"), 6))
for c, C1, Kmeas in ((5, 1.10702, 0.3507), (8, 1.08185, 0.3515), (13, 1.06984, 0.3486), (20, 1.06603, 0.3460),
                     (30, 1.06398, 0.3440), (40, 1.06318, 0.3430), (50, 1.06272, 0.3423)):
    x1 = g1 / (4 * pi * c)
    base = K16 * C1 * mp.exp(-2 * f1(x1))
    print("c = %2d: 16K2 C_1 = %.4f ; x e^{-2 f1(x1)} = %.4f ; x (1 + <t^2>/(8 pi c)) = %.4f ; measured K = %.4f" % (
        c, float(K16 * C1), float(base), float(base * (1 + T2 / (8 * pi * c))), Kmeas))
