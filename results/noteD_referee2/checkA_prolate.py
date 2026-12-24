"""Referee 2, check A: the prolate statements of noteD_factor_law.tex, with code written from scratch.

Method (independent of results/exp25_theory): the solution of ((1-z^2) psi')' + (chi - a^2 z^2) psi = 0 that is
regular at z = 1 is expanded in powers of u = 1 - z,  psi = sum b_k u^k, b_0 = 1:
    2 (j+1)^2 b_{j+1} = (j(j+1) - chi + a^2) b_j - 2 a^2 b_{j-1} + a^2 b_{j-2}.
Then m(w) = int_0^1 psi z^(w-1) dz = sum b_k B(w, k+1).   The eigenvalue chi_n is found by shooting
(psi'(0) = 0 for even n, psi(0) = 0 for odd n); no matrix is used.
"""
import sys, time
from mpmath import mp, mpf, mpc, pi, sqrt, asin, acos, log, exp, cosh, sinh, tanh, asinh, gamma, besseli, findroot, cos, sin, tan, quad, loggamma

out = []
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); sys.stdout.flush(); out.append(s)

def coeffs(a, chi, K):
    b = [mpf(1)]
    a2 = a*a
    for j in range(K):
        v = (j*(j+1) - chi + a2)*b[j]
        if j >= 1: v -= 2*a2*b[j-1]
        if j >= 2: v += a2*b[j-2]
        b.append(v/(2*(j+1)**2))
    return b

def psi0(b):   return sum(b)
def dpsi0(b):  return -sum(k*bk for k, bk in enumerate(b))

def mellin(b, w):
    """sum b_k B(w,k+1); B(w,1) = 1/w, B(w,k+1) = B(w,k) k/(w+k)."""
    B = 1/w
    s = b[0]*B
    for k in range(1, len(b)):
        B = B*k/(w+k)
        s += b[k]*B
    return s

def chi_n(a, n, K):
    guess = (2*n+1)*a - mpf(n*n+n)/2 - mpf(3)/4          # DLMF 30.9.1, two terms
    f = (lambda chi: dpsi0(coeffs(a, chi, K))) if n % 2 == 0 else (lambda chi: psi0(coeffs(a, chi, K)))
    return findroot(f, (guess - mpf('0.01'), guess + mpf('0.01')), solver='secant', tol=mpf(10)**(-mp.dps + 40), maxsteps=60)

def Phi(a, kap, w):
    W = w/a
    o = asinh(W/2)
    A = sinh(o)*log(1-exp(-2*o)) + exp(-o)
    return a*A - log(a) - mpf(5)/4*log(2) + o/4 - mpf(3)/4*log(sinh(o)) - log(cosh(o))/2 + kap/4*log(tanh(o/2))

def theta(a, chi, b, w):
    return log(mellin(b, w)*exp(-Phi(a, chi/a, w)))      # psi(1) = 1

g = lambda x: 2*pi*(x*asin(x) + sqrt(1-x*x) - 1)
f1n = lambda x, n: -(n+mpf(1)/2)*log(cos(asin(x)/2)) - log(cos(asin(x)))/2

t0 = time.time()
# ------------------------------------------------------------------ A1: the recurrence (rec), also off the half-plane Re w > 2
P("A1  three-term recurrence  -(w-1)(w-2) m(w-2) + (w(w-1)-chi) m(w) + a^2 m(w+2) = 0")
for c, dps, K, n in [(2, 120, 900, 0), (2, 120, 900, 3), (5, 160, 1200, 4), (13, 260, 2200, 4)]:
    mp.dps = dps
    a = 2*pi*c
    chi = chi_n(a, n, K)
    b = coeffs(a, chi, K)
    P("    c=%d n=%d: chi_n = %s   (DLMF two terms: %s)   last |b_K| = %s" % (c, n, mp.nstr(chi, 25), mp.nstr((2*n+1)*a - mpf(n*n+n)/2 - mpf(3)/4, 12), mp.nstr(abs(b[-1]), 3)))
    for w in [mpc('2.7', '1.3'), mpc('2.5', 4*c*1.0), mpc('0.3', '2.0'), mpc('-1.6', '5.5')]:
        t1, t2, t3 = -(w-1)*(w-2)*mellin(b, w-2), (w*(w-1)-chi)*mellin(b, w), a*a*mellin(b, w+2)
        P("        w=%s: |residual|/max term = %s" % (mp.nstr(w, 5), mp.nstr(abs(t1+t2+t3)/max(abs(t1), abs(t2), abs(t3)), 3)))
    # the same for a chi that is NOT an eigenvalue (the proposition does not need the eigenvalue condition)
    chi2 = chi + mpf('0.777')*a
    b2 = coeffs(a, chi2, K)
    w = mpc('2.5', 4*c*1.0)
    t1, t2, t3 = -(w-1)*(w-2)*mellin(b2, w-2), (w*(w-1)-chi2)*mellin(b2, w), a*a*mellin(b2, w+2)
    P("        non-eigenvalue chi = chi_n + 0.777a, w=%s: %s" % (mp.nstr(w, 5), mp.nstr(abs(t1+t2+t3)/max(abs(t1), abs(t2), abs(t3)), 3)))
    # one direct quadrature of m(w), to check the Beta series itself
    if c == 2:
        w = mpc('0.5', '3')
        psi = lambda z: sum(bk*(1-z)**k for k, bk in enumerate(b[:400]))
        mq = quad(lambda z: psi(z)*z**(w-1), [0, mpf('0.001'), mpf('0.05'), mpf('0.5'), 1])
        P("        direct quadrature of m(1/2+3i) against the Beta series: rel. diff = %s" % mp.nstr(abs(mq-mellin(b, w))/abs(mq), 3))
P("    [%.0f s]" % (time.time()-t0))

# ------------------------------------------------------------------ A2: Theorem (main), complex form, eigenfunctions
P("A2  Theorem (main): theta = ln(m(w)/psi(1)) - Phi, printed as a*theta (complex), w = 1/2 + i a tau")
for c, dps, K, n in [(13, 260, 2200, 0), (13, 260, 2200, 4), (50, 620, 5200, 0), (50, 620, 5200, 4)]:
    mp.dps = dps
    a = 2*pi*c
    chi = chi_n(a, n, K)
    b = coeffs(a, chi, K)
    P("    c=%d n=%d chi_n/a = %s  last |b_K| = %s" % (c, n, mp.nstr(chi/a, 15), mp.nstr(abs(b[-1]), 3)))
    for tau in ['0.2', '0.6', '1.0', '1.4', '1.8']:
        th = theta(a, chi, b, mpc(mpf(1)/2, a*mpf(tau)))
        P("        tau=%s: a*theta = %s   |theta| a/ln a = %s" % (tau, mp.nstr(a*th, 5), mp.nstr(abs(th)*a/log(a), 4)))
    if n == 4:
        # the real form (T1) and Corollary (shape), with the exact kappa_n and with kappa = 2n+1
        for xx in ['0.3', '0.8']:
            x = mpf(xx); p = asin(x); t = 2*a*x
            lm = log(abs(mellin(b, mpc(mpf(1)/2, t))))
            T1 = a*(cos(p)+p*sin(p)-pi/2*sin(p)) - log(2*a) - log(sin(p)*cos(p))/2 + chi/a/4*log(tan(p/2))
            cn = a - mpf(2*n+3)/4*log(2*a) - mpf(2*n+1)/4*log(2)
            shape = -pi*t/4 + mpf(2*n-1)/4*log(t) + c*g(x) + f1n(x, n) + cn
            P("        x=%s: ln|m| - (T1) = %s ;  ln|m| - (shape, kappa=2n+1) = %s ;  (kappa_n-(2n+1))/4 ln tan(p/2) = %s" % (
                xx, mp.nstr(lm-T1, 5), mp.nstr(lm-shape, 5), mp.nstr((chi/a-(2*n+1))/4*log(tan(p/2)), 5)))
    P("    [%.0f s]" % (time.time()-t0))

# ------------------------------------------------------------------ A3: Theorem (main) for chi that is not an eigenvalue
P("A3  Theorem (main) for non-eigenvalues chi = kappa a (psi regular at 1, not an eigenfunction)")
for c, dps, K in [(13, 260, 2200), (50, 620, 5200)]:
    mp.dps = dps
    a = 2*pi*c
    for kap in ['0', '2.3', '6.0']:
        chi = mpf(kap)*a
        b = coeffs(a, chi, K)
        vals = [theta(a, chi, b, mpc(mpf(1)/2, a*mpf(tau))) for tau in ['0.2', '1.0', '1.8']]
        P("    c=%d kappa=%s: a*theta at tau=0.2,1.0,1.8: %s" % (c, kap, [mp.nstr(a*v, 4) for v in vals]))
P("    [%.0f s]" % (time.time()-t0))

# ------------------------------------------------------------------ A4: the prolate model G^P at c = 13
P("A4  the model factor G^P at c=13 (m_c = combination of m_0, m_4 with m_c(1)=0), against c g + f_1")
mp.dps = 260
c = 13; a = 2*pi*c; K = 2200
chi0 = chi_n(a, 0, K); chi4 = chi_n(a, 4, K)
b0 = coeffs(a, chi0, K); b4 = coeffs(a, chi4, K)
m01, m41 = mellin(b0, mpf(1)), mellin(b4, mpf(1))
mc = lambda w: mellin(b4, w)*m01 - mellin(b0, w)*m41
Mh = lambda w: w*(w-1)/8*pi**(-w/2)*gamma(w/2)
def lnGP(t):
    w = mpc(mpf(1)/2, t)
    return log((mc(w)/mc(mpf(1)/2))/(Mh(w)/Mh(mpf(1)/2)))
L = log(mpf(c))
for label, t in [("t/c=1", mpf(c)), ("t/c=4", 4*mpf(c)), ("t/c=10", 10*mpf(c)), ("lattice j=60 (largest x<=0.9)", 2*pi*60/L), ("lattice j=20", 2*pi*20/L)]:
    x = t/(4*pi*c)
    v = lnGP(t)
    d = v.real - c*g(x) - f1n(x, 4)
    P("    %s  x=%s: ln G^P = %s (imag %s);  ln G^P - c g - f_1 = %s;  times c: %s;  share of m_0 term: %s" % (
        label, mp.nstr(x, 5), mp.nstr(v.real, 10), mp.nstr(v.imag, 3), mp.nstr(d, 8), mp.nstr(c*d, 5),
        mp.nstr(abs(mellin(b0, mpc(mpf(1)/2, t))*m41/(mellin(b4, mpc(mpf(1)/2, t))*m01)), 3)))
# connection constants: ln|m_n| - ln|m_n^Hermite| - c g - f_{1,n} at one height (should be -E_n(a), a small number)
P("    psi_n(0)/psi_n(1): n=0: %s, n=4: %s" % (mp.nstr(psi0(b0), 6), mp.nstr(psi0(b4), 6)))
P("    [%.0f s]" % (time.time()-t0))

# ------------------------------------------------------------------ A5: the Bessel series of Proposition (bessel)
P("A5  Proposition (bessel) at c=2: m_n(w) = psi_n(1) (1/2) Gamma(s) (2/a)^s sum beta_j I_{s+j}(a)")
mp.dps = 60
c = 2; a = 2*pi*c; K = 700
for n in (0, 1, 2, 3):
    e = n % 2
    chi = chi_n(a, n, K)
    b = coeffs(a, chi, K)
    beta = [mpf(1)]
    J = 90
    for j in range(J):
        prev = beta[j-1] if j >= 1 else mpf(0)
        beta.append(-((chi - e*(e+1) - 2*j*(2*j+1+2*e))*beta[j] - (2*j-1+2*e)*a*prev)/(2*(j+1)*a))
    for w in [mpc('0.5', '3'), mpc('0.5', '20'), mpf(2)]:
        s = (w+e)/2
        ser = gamma(s)/2*(2/a)**s*sum(beta[j]*besseli(s+j, a) for j in range(J+1))
        mm = mellin(b, w)
        P("    n=%d w=%s: rel. diff = %s   (last term/sum: %s)" % (n, mp.nstr(w, 4), mp.nstr(abs(ser-mm)/abs(mm), 3),
          mp.nstr(abs(beta[J]*besseli(s+J, a))/abs(sum(beta[j]*besseli(s+j, a) for j in range(J+1))), 3)))
P("    [%.0f s]" % (time.time()-t0))
open(__file__.replace('.py', '.txt'), 'w').write("\n".join(out) + "\n")
