"""Referee 2, check B: closed formulas and small lemmas of noteD_factor_law.tex.
Independent of the project's code. mpmath only. Runs in a few seconds."""
from mpmath import mp, mpf, mpc, pi, sqrt, asin, acos, log, exp, cosh, sinh, tanh, acosh, quad, airyai, airybi, atan, findroot, diff, cos, sin, tan, inf, e

mp.dps = 40
out = []
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); out.append(s)

# ---- g, f_1, identity (id), g(1)
g = lambda x: 2*pi*(x*asin(x) + sqrt(1-x*x) - 1)
H2 = lambda v: pi*(sqrt(4-v*v) - v*acos(v/2))
f1n = lambda x, n: -(n+mpf(1)/2)*log(cos(asin(x)/2)) - log(cos(asin(x)))/2
P("B1 g(1) - (pi^2-2pi) =", g(mpf(1)) - (pi**2-2*pi))
for x in [mpf('0.1'), mpf('0.5'), mpf('0.9')]:
    P("B2 identity (id) residual at x=%s:" % x, 4*pi + 2*g(x) - 2*pi**2*x - 2*H2(2*x))
x = mpf('0.01')
P("B3 Taylor g: (g - pi x^2 - pi x^4/12)/x^6 =", (g(x) - pi*x**2 - pi*x**4/12)/x**6, " pi/40 =", pi/40)
P("B3 Taylor f_1: f_{1,4}(x)/x^2 at x=0.01 =", f1n(x, 4)/x**2, " 13/16 =", mpf(13)/16)
P("B3 1/(16 pi) =", 1/(16*pi), " 1/(3072 pi^3) =", 1/(3072*pi**3))

# ---- Lemma (integral)
for x in [mpf('0.3'), mpf('0.7'), mpf('0.95')]:
    lhs = x*x*2/pi*quad(lambda q: 1/(cosh(q)*(cosh(q)**2 - x*x)), [0, 1, 5, 40, inf])
    P("B4 Lemma integral x=%s: lhs - rhs =" % x, lhs - (1/sqrt(1-x*x) - 1))

# ---- integral of ln(1+e^{-2q}) dt above the edge = 2c(1-ln2) (per c)
I = quad(lambda q: log(1+exp(-2*q))*sinh(q), [0, 1, 5, 30, 200])
P("B5 int_0^inf ln(1+e^-2q) sinh q dq - (1-ln2) =", I - (1-log(2)))

# ---- Step 2/3 of the proof: R_1 and the defect
def om(W):
    # W = 2 sinh(omega), Re omega >= 0
    from mpmath import asinh
    return asinh(W/2)
def mu(W):
    return 1 - exp(-2*om(W))
def R1(W, kap):
    o = om(W)
    return (-3 + exp(-o)*(2*sinh(o)+kap) + 2*exp(-o)/cosh(o))/(2*cosh(o))
def defect(Wp, h, kap):
    W = Wp + 2*h
    R = lambda V: mu(V) + h*R1(V, kap)
    return (W-h)*(W-2*h)/(W*W - h*W - kap*h + R(W)) - R(Wp)
for Wp, kap in [(mpc('0.0', '0.7'), mpf(9)), (mpc('0.3', '1.6'), mpf(1)), (mpc('5', '1.9'), mpf(9)), (mpc('60', '0.2'), mpf(9))]:
    vals = [abs(defect(Wp, mpf(10)**(-k), kap))/mpf(10)**(-2*k) for k in (2, 3, 4, 5)]
    P("B6 |D|/h^2 at W'=%s kappa=%s for h=1e-2..1e-5:" % (Wp, kap), [mp.nstr(v, 8) for v in vals],
      " times (1+|W'|^2):", mp.nstr(vals[-1]*(1+abs(Wp)**2), 8))
# first-order condition for R_1 (the displayed identity), to 35 digits
for Wp, kap in [(mpc('0.2', '1.3'), mpf(9)), (mpc('2.5', '0.4'), mpf(3))]:
    m_ = mu(Wp); mup = diff(mu, Wp)
    lhs = R1(Wp, kap)*(Wp**2 + 2*m_)/(Wp**2 + m_)
    rhs = 2*mup + m_*(-3/Wp + (Wp+kap)/(Wp**2+m_))
    o = om(Wp)
    P("B7 first-order condition residual:", abs(lhs-rhs), "  mu' - e^{-2w}/cosh w:", abs(mup - exp(-2*o)/cosh(o)),
      "  second form of R1/mu:", abs(R1(Wp, kap)/m_ - (-3*exp(o) + 2*sinh(o) + kap + 2/cosh(o))/(2*sinh(2*o))))
# antiderivatives A and B of Lemma (trap)
A = lambda o: sinh(o)*log(1-exp(-2*o)) + exp(-o)
def B(o, kap): return -o - mpf(3)/4*log(1-exp(-2*o)) + kap/4*log(tanh(o/2)) + log(tanh(o))/2
o0 = mpc('0.4', '0.9'); kap = mpf(9)
P("B8 dA/dw - cosh w ln(1-e^-2w):", abs(diff(A, o0) - cosh(o0)*log(1-exp(-2*o0))))
W0 = 2*sinh(o0)
P("B8 dB/dw - (R1/mu) cosh w:", abs(diff(lambda o: B(o, kap), o0) - R1(W0, kap)/mu(W0)*cosh(o0)))
# Phi = aA - ln a - 1/2 ln(1-e^-2w) + B  versus the Phi of the theorem
a = mpf(100)
Phi_thm = a*A(o0) - log(a) - mpf(5)/4*log(2) + o0/4 - mpf(3)/4*log(sinh(o0)) - log(cosh(o0))/2 + kap/4*log(tanh(o0/2))
Phi_lem = a*A(o0) - log(a) - log(1-exp(-2*o0))/2 + B(o0, kap)
P("B8 Phi(theorem) - Phi(lemma trap):", abs(Phi_thm - Phi_lem))
# arcsinh y >= 0.88 min(y,1)
from mpmath import asinh
P("B9 arcsinh(1) =", asinh(mpf(1)), " min over y in (0,1] of arcsinh(y)/y =", min(asinh(mpf(k)/100)/(mpf(k)/100) for k in range(1, 101)))

# ---- Corollary (shape): identity for the order-one terms
for n in (0, 1, 4):
    p = mpf('0.83')
    lhs = -log(sin(p)*cos(p))/2 + mpf(2*n+1)/4*log(tan(p/2))
    rhs = mpf(2*n-1)/4*log(sin(p)) + f1n(sin(p), n) - mpf(2*n+1)/4*log(2)
    P("B10 identity in the proof of Cor. shape, n=%d:" % n, abs(lhs-rhs))

# ---- Airy phase: where is Phi_A/pi = 0.01 ?
PhiA = lambda Z: atan(airyai(Z)/airybi(Z))
P("B11 Phi_A(0)/pi =", PhiA(0)/pi, " (1/6 expected)")
for Z in ['1.5', '1.55', '1.58', '1.6']:
    P("B11 Phi_A(%s)/pi =" % Z, mp.nstr(PhiA(mpf(Z))/pi, 6))
Z01 = findroot(lambda Z: PhiA(Z)/pi - mpf('0.01'), mpf('1.55'))
P("B11 Phi_A/pi = 0.01 at Z =", mp.nstr(Z01, 8), "; coefficient Z*2^(2/3) =", mp.nstr(Z01*2**(mpf(2)/3), 6),
  "; with Z=1.55:", mp.nstr(mpf('1.55')*2**(mpf(2)/3), 6), "; with Z=1.5:", mp.nstr(mpf('1.5')*2**(mpf(2)/3), 6))
P("B11 t_last by the printed formula 4 pi c - 4.5 - 2.4 (2 pi c)^(1/3):")
for c in (5, 8, 13, 20, 30, 40, 50, 100, 250):
    P("     c=%d: %s   (with the true coefficient %s: %s)" % (c, mp.nstr(4*pi*c - mpf('4.5') - mpf('2.4')*(2*pi*c)**(mpf(1)/3), 7),
      mp.nstr(Z01*2**(mpf(2)/3), 4), mp.nstr(4*pi*c - mpf('4.5') - Z01*2**(mpf(2)/3)*(2*pi*c)**(mpf(1)/3), 7)))
P("B11 one unit of Z in height, c=13,50,250:", [mp.nstr(2**(mpf(2)/3)*(2*pi*c)**(mpf(1)/3), 4) for c in (13, 50, 250)])

# ---- counting law and level formula numbers
cnt = lambda c, X: 2*c*(acosh(X)*X - sqrt(X*X-1))
P("B12 counting law 2c(q cosh q - sinh q):", [(c, X, mp.nstr(cnt(c, mpf(X)), 5)) for c, X in [(5, '1.25'), (13, '2'), (20, '4'), (30, '8'), (13, '10'), (5, '4')]])
def mfar(c, x, n=4, second=True):
    q = acosh(x)
    v = 2*c*(exp(-q) - cosh(q)*log(1+exp(-2*q)))
    if second: v -= mpf(2*n+1)/(4*pi)*asin(1/x)
    return v
Ns = 2*250*log(mpf(250))
P("B13 N* at c=250 =", mp.nstr(Ns, 7), "; ACL counts: first term / with second term:",
  [(N, mp.nstr(mfar(250, N/Ns, second=False), 6), mp.nstr(mfar(250, N/Ns), 6)) for N in (3000, 4000, 5000)])
P("B13 2c(1-ln2)-11/8 at c=13, 50:", mp.nstr(26*(1-log(2)) - mpf(11)/8, 5), mp.nstr(100*(1-log(2)) - mpf(11)/8, 5))
P("B13 r_0 for n=4:", mpf(1)/8 - mpf(3)/2 + mpf(1)/4 + mpf(9)/8)
P("B14 (2/pi) arcsin(1/u), u=2,4,8,16:", [mp.nstr(2/pi*asin(mpf(1)/u), 4) for u in (2, 4, 8, 16)])
P("B14 (2/pi) arcsec X, X=1.2,1.5,2,3,5,10,20:", [mp.nstr(2/pi*acos(1/mpf(X)), 5) for X in ('1.2', '1.5', '2', '3', '5', '10', '20')])
P("B15 N* = 2 c ln c:", [(c, mp.nstr(2*c*log(mpf(c)), 5)) for c in (5, 8, 13, 20, 30, 40, 50, 64, 67, 80, 100, 250, 256)])
P("B15 Fuchs constant 2 sqrt(pi) 8^4 (2 pi)^(9/2)/4! =", mp.nstr(2*sqrt(pi)*8**4*(2*pi)**(mpf(9)/2)/24, 12), "  2^14 sqrt2 pi^5/3 =", mp.nstr(2**14*sqrt(2)*pi**5/3, 12))
N2 = mpf('0.31975181196162128512')
P("B15 3/(2 sqrt2 N_2) =", mp.nstr(3/(2*sqrt(2)*N2), 6), "; 3.317 ln(4c), c=5,50:", mp.nstr(3/(2*sqrt(2)*N2)*log(mpf(20)), 4), mp.nstr(3/(2*sqrt(2)*N2)*log(mpf(200)), 4))

# ---- Finding (extra)(a): drift factors implied by a constant D/(-ln cos(p/2))
def lc2(x): return -log(cos(asin(x)/2))
def drift(xa, xb):
    r = lambda x: (lc2(x)/x**2, lc2(x)/sin(asin(x)/2)**2, lc2(x)/(-log(cos(asin(x)))))
    ra, rb = r(mpf(xa)), r(mpf(xb))
    return [mp.nstr(rb[i]/ra[i], 4) for i in range(3)]
P("B16 if D ~ -ln cos(p/2) exactly: drift of D/s^2, D/sin^2(p/2), D/(-ln cos p) from x=0.084 to 0.793:", drift('0.0836', '0.7926'),
  " and to x=0.876:", drift('0.0836', '0.8761'))
# (cos p/2)^(2 eta), eta = 1.39 at the x_k of Finding (range)
P("B17 (cos p/2)^(2*1.39) at x=0.376,0.631,0.749,0.798,0.862:", [mp.nstr(cos(asin(mpf(x))/2)**(2*mpf('1.39')), 4) for x in ('0.376', '0.631', '0.749', '0.798', '0.862')])
# Aitken on the eta sequence at c=13 (Table eta)
s = [mpf('0.509'), mpf('0.418'), mpf('0.339')]
P("B18 Aitken limit of eta at c=13 from N=480,960,1920:", mp.nstr(s[2] - (s[2]-s[1])**2/((s[2]-s[1])-(s[1]-s[0])), 4))
open(__file__.replace('.py', '.txt'), 'w').write("\n".join(out) + "\n")
