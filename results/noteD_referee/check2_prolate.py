"""Referee check 2 for noteD (independent code, mpmath only, small):
 (a) Proposition 1 (three-term recurrence for the Mellin transform of a prolate function),
 (b) the saddle-point formula (12): m_n/m_n^H = exp(c g) cos(p/2)^-(n+1/2) cos(p)^-1/2 (1 + O(1/c)),
 (c) the characteristic root quoted at c = 20, x = 0.9, n = 0,
 (d) the Fuchs constant of delta_4 at c = 13 and c = 30.
Prolate functions: expansion in normalised Legendre polynomials (even degrees), inverse iteration."""
import sys
import mpmath as mp

pi = mp.pi


def prolate_even(cS, n, K):
    """Coefficients beta_k (k = 0, 2, ..., 2K-2) of the n-th prolate function (n even) of
    -((1-z^2) psi')' + cS^2 z^2 psi = chi psi in the normalised Legendre basis, and chi."""
    ks = [2 * j for j in range(K)]
    diag = [k * (k + 1) + cS ** 2 * (2 * k * (k + 1) - 1) / ((2 * k + 3) * (2 * k - 1)) for k in ks]
    off = [cS ** 2 * (k + 2) * (k + 1) / ((2 * k + 3) * mp.sqrt((2 * k + 1) * (2 * k + 5))) for k in ks[:-1]]

    def solve(shift, rhs):
        # Thomas algorithm for (A - shift) x = rhs
        b = [d - shift for d in diag]
        r = list(rhs)
        cp = [mp.mpf(0)] * K
        for i in range(K):
            if i == 0:
                den = b[0]
            else:
                den = b[i] - off[i - 1] * cp[i - 1]
                r[i] = r[i] - off[i - 1] * r[i - 1]
            if i < K - 1:
                cp[i] = off[i] / den
            r[i] = r[i] / den
        for i in range(K - 2, -1, -1):
            r[i] = r[i] - cp[i] * r[i + 1]
        return r

    def rayleigh(x):
        Ax = [diag[i] * x[i] + (off[i] * x[i + 1] if i < K - 1 else 0) + (off[i - 1] * x[i - 1] if i > 0 else 0) for i in range(K)]
        return sum(a * b for a, b in zip(x, Ax)) / sum(a * a for a in x)

    shift = (2 * n + 1) * cS - mp.mpf(n * n + n + 1.5) / 2 + mp.mpf("0.123")
    x = [mp.mpf(1) / (1 + i) for i in range(K)]
    for it in range(60):
        x = solve(shift, x)
        nrm = mp.sqrt(sum(a * a for a in x))
        x = [a / nrm for a in x]
        new = rayleigh(x)
        if it > 3 and abs(new - shift) < mp.mpf(10) ** (-(mp.mp.dps - 8)) * abs(new):
            shift = new
            break
        if it >= 3:
            shift = new + mp.mpf(10) ** (-(mp.mp.dps // 2))  # Rayleigh-quotient iteration, kept off the pole
    return ks, x, rayleigh(x)


def mellin(ks, beta, w):
    """m(w) = int_0^1 psi(z) z^(w-1) dz, continued in w (poles at w = 0, -2, ...)."""
    I = 1 / w
    tot = 0
    for k, b in zip(ks, beta):
        tot += b * mp.sqrt((2 * k + 1) / mp.mpf(2)) * I
        I = I * (w - 1 - k) / (w + k + 2)
    return tot


def legendre0(k):
    v = mp.mpf(1)
    for j in range(1, k // 2 + 1):
        v *= -(2 * j - 1) / mp.mpf(2 * j)
    return v


def g(x):
    return 2 * pi * (x * mp.asin(x) + mp.sqrt(1 - x * x) - 1)


def f1(x, n):
    p = mp.asin(x)
    return -(n + mp.mpf(1) / 2) * mp.log(mp.cos(p / 2)) - mp.log(mp.cos(p)) / 2


def mH(c, n, w):
    base = (pi * c) ** (-w / 2) * mp.gamma(w / 2) / 2
    return base * (4 * w * w - 4 * w + 3) if n == 4 else base


print("== (a) Proposition 1: -(w-1)(w-2) m(w-2) + w(w-1) m(w) + a^2 m(w+2) - chi m(w)")
mp.mp.dps = 60
for c in (2, 5):
    a = 2 * pi * c
    for n in (0, 4):
        ks, beta, chi = prolate_even(a, n, 90)
        for w in (mp.mpc("3.3", "1.7"), mp.mpc("0.5", "5.0")):
            m0, mm, mpl = mellin(ks, beta, w), mellin(ks, beta, w - 2), mellin(ks, beta, w + 2)
            res = -(w - 1) * (w - 2) * mm + w * (w - 1) * m0 + a * a * mpl - chi * m0
            print("c = %d n = %d w = %s: chi = %s (leading (2n+1) 2 pi c = %s)  |residual| / |chi m(w)| = %s" % (
                c, n, mp.nstr(w, 4), mp.nstr(chi, 12), mp.nstr((2 * n + 1) * a, 8), mp.nstr(abs(res) / abs(chi * m0), 3)))
# direct quadrature cross-check of the closed-form Mellin transform (c = 2, n = 4, Re w > 2)
ks, beta, chi = prolate_even(2 * pi * 2, 4, 90)
psi = lambda z: sum(b * mp.sqrt((2 * k + 1) / mp.mpf(2)) * mp.legendre(k, z) for k, b in zip(ks[:40], beta[:40]))
mp.mp.dps = 25
wq = mp.mpc("3.3", "1.7")
q = mp.quad(lambda z: psi(z) * z ** (wq - 1), mp.linspace(0, 1, 9))
print("quadrature against closed form of m(w), c = 2, n = 4, w = 3.3+1.7i: relative difference", mp.nstr(abs(q - mellin(ks, beta, wq)) / abs(q), 3))

print("\n== (b) saddle-point formula: c * ( ln|R_n(t)/R_n(0)| - c g(x) - f1_n(x) ),  R_n = m_n/m_n^H,  s = t/c")
print("   (project file results/exp24/theory_helper/t3_analysis.txt, first two blocks, gives for c = 5: n=0: 8.120e-03 (s=4), 5.707e-02 (s=8); n=4: -7.180e-02, 2.293e-01;")
print("    c = 8: n=0: 7.893e-03, 5.419e-02; n=4: -7.207e-02, 1.952e-01;  c = 20: n=0: 7.683e-03, 5.170e-02; n=4: -7.211e-02, 1.706e-01)")
for c, dps, K in ((5, 90, 110), (8, 110, 140), (20, 200, 260)):
    mp.mp.dps = dps
    a = 2 * pi * c
    for n in (0, 4):
        ks, beta, chi = prolate_even(a, n, K)
        w0 = mp.mpf(1) / 2
        R0 = mellin(ks, beta, w0) / mH(c, n, w0)
        out = []
        for s in (4, 8):
            t = mp.mpf(s) * c
            w = mp.mpc(w0, t)
            R = mellin(ks, beta, w) / mH(c, n, w)
            x = t / (4 * pi * c)
            lnR = mp.log(abs(R / R0))
            out.append("s = %d: ln|R/R0| = %s, c g + f1 = %s, c x remainder = %s, phase = %s" % (
                s, mp.nstr(lnR, 10), mp.nstr(c * g(x) + f1(x, n), 10), mp.nstr(c * (lnR - c * g(x) - f1(x, n)), 4),
                mp.nstr(mp.arg(R / R0), 3)))
        print("c = %d n = %d: " % (c, n) + " | ".join(out))
        if c == 20 and n == 0:
            x = mp.mpf("0.9")
            w = mp.mpc(w0, 4 * pi * c * x)
            rho = mellin(ks, beta, w + 2) / mellin(ks, beta, w)
            print("   (c) c = 20, n = 0, x = 0.9: m(w+2)/m(w) = %s ; rho_+ = 2x e^{i acos x} = %s  (note: 1.623+0.732i and 1.620+0.785i)" % (
                mp.nstr(rho, 5), mp.nstr(2 * x * mp.exp(1j * mp.acos(x)), 5)))

print("\n== (d) delta_4 = 1 - |chi_4| against (2^14 sqrt2 pi^5 / 3) c^(9/2) e^(-4 pi c)")
for c, dps, K in ((13, 130, 190), (30, 240, 330)):
    mp.mp.dps = dps
    a = 2 * pi * c
    ks, beta, chi = prolate_even(a, 4, K)
    integral = mp.sqrt(2) * beta[0]
    psi0 = sum(b * mp.sqrt((2 * k + 1) / mp.mpf(2)) * legendre0(k) for k, b in zip(ks, beta))
    mu = integral / psi0
    lam = a / (2 * pi) * mu ** 2
    d4 = 1 - mp.sqrt(lam)
    fuchs = 2 ** 14 * mp.sqrt(2) * pi ** 5 / 3 * mp.mpf(c) ** (mp.mpf(9) / 2) * mp.exp(-4 * pi * c)
    print("c = %d: delta_4 = %s ; Fuchs leading term = %s ; ratio = %s ; last Legendre coefficient %s (project: 2.485468e-60, ratio 0.9050 at c = 13; 1.8921355e-151, 0.9583 at c = 30)" % (
        c, mp.nstr(d4, 8), mp.nstr(fuchs, 8), mp.nstr(d4 / fuchs, 5), mp.nstr(abs(beta[-1]), 3)))
