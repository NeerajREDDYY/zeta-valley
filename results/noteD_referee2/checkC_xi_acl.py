"""Referee 2, check C: the constants of Xi and the test on the nine published digit counts at lambda^2 = 250.
Written from scratch; uses only mpmath (zetazero, zeta, loggamma). No project code, no project data."""
import sys, time
from mpmath import mp, mpf, mpc, pi, sqrt, asin, log, exp, cos, zeta, gamma, loggamma, quad, diff, zetazero, log10, re, im

out = []
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); sys.stdout.flush(); out.append(s)
t0 = time.time()
mp.dps = 30
def xiR(s): return s*(s-1)/2*pi**(-s/2)*gamma(s/2)*zeta(s)
def Xi(t): return re(xiR(mpc(mpf(1)/2, t)))

# ---- N_2 and <t^2>
pts = list(range(0, 81, 4))
I0 = quad(lambda t: Xi(t)**2, pts)
I2 = quad(lambda t: t*t*Xi(t)**2, pts)
N2 = I0/pi                       # (1/2pi) int over the whole line
t2 = I2/I0
P("C1 N_2 =", mp.nstr(N2, 12), "(note: 0.3197518);  <t^2> =", mp.nstr(t2, 12), "(note: 10.20756);  Xi(0) =", mp.nstr(Xi(0), 10))

# ---- I_1^infinity, the limit ratio, the two-term value
g1 = im(zetazero(1))
Iinf = quad(lambda t: Xi(t)**2*g1**2/(g1**2 - t*t), pts)/(pi*N2)
P("C2 I_1^inf = (1/(2 pi N_2)) int Xi^2 g1^2/(g1^2 - t^2) dt =", mp.nstr(Iinf, 10), "(note: 1.0613, 1.061313);  two-term 1 + <t^2>/g1^2 =", mp.nstr(1 + t2/g1**2, 8), "(note: 1.0511)")
dXi1 = diff(Xi, g1)
P("C2 Xi'(gamma_1) =", mp.nstr(dXi1, 10), ";  N_2 I_1^inf/(g1 Xi'(g1)^2) =", mp.nstr(N2*Iinf/(g1*dXi1**2), 8), "(note: 1.256e4)")
for c in (5, 13, 50, 64, 80, 100):
    x = g1/(4*pi*c); p = asin(x)
    gx = 2*pi*(x*asin(x) + sqrt(1-x*x) - 1)
    f1 = -mpf(9)/2*log(cos(p/2)) - log(cos(p))/2
    C1 = Iinf + 1/sqrt(1-x*x) - 1
    val = N2*(1 + t2/(8*pi*c))*C1/(g1*dXi1**2*exp(2*c*gx + 2*f1))
    P("C3 law (zerolaw) at k=1 with I_1^inf and the closed form of T_1, c=%d: (z1-g1)/eps = %s" % (c, mp.nstr(val, 8)))
P("    (note: 11166.80/1.00088 = %s at c=64, 11432.79/1.00071 = %s at c=80, 11642.5 at c=100)" % (mp.nstr(mpf('11166.80')/mpf('1.00088'), 8), mp.nstr(mpf('11432.79')/mpf('1.00071'), 8)))

# ---- Table (acl): lambda^2 = 250, eps = 10^-1345.94, C_k = 1 + <t^2>/g^2 + (1-x^2)^(-1/2) - 1, no norm factor
c = 250
acl = {1: '1341.86', 10: '1320.69', 50: '1261.17', 100: '1200.94', 150: '1148.52', 200: '1099.48', 649: '749.07', 1000: '535.23', 1700: '213.96'}
def log10_dXi(gam):
    """log10 |Xi'(gamma)| = log10 | (1/2) rho (rho-1) pi^(-rho/2) Gamma(rho/2) zeta'(rho) |"""
    rho = mpc(mpf(1)/2, gam)
    return (log(abs(rho*(rho-1)/2)) - log(pi)/4 + re(loggamma(rho/2)) + log(abs(zeta(rho, derivative=1))))/log(10)
P("C4 Table (acl):  k, gamma_k, x_k, D(ACL), D(law, full), full-ACL, without T_k - ACL, first term of g - ACL, G=1 - ACL")
ld = {}
for k in sorted(acl):
    gam = im(zetazero(k))
    x = gam/(4*pi*c); p = asin(x)
    gx = 2*pi*(x*asin(x) + sqrt(1-x*x) - 1)
    f1 = -mpf(9)/2*log(cos(p/2)) - log(cos(p))/2
    l = log10_dXi(gam); ld[k] = l
    base = mpf('1345.94') - log10(N2) + log10(gam) + 2*l
    Cfull = 1 + t2/gam**2 + 1/sqrt(1-x*x) - 1
    Cno = 1 + t2/gam**2
    Dfull = base - log10(Cfull) + (2*c*gx + 2*f1)/log(10)
    DnoT = base - log10(Cno) + (2*c*gx + 2*f1)/log(10)
    Dfirst = base - log10(Cfull) + (gam**2/(8*pi*c))/log(10)
    Dnone = base - log10(Cfull)
    A = mpf(acl[k])
    P("    %5d %10s %7s %8s %9s %+7.3f %+7.3f %+7.2f %+8.2f" % (k, mp.nstr(gam, 7), mp.nstr(x, 4), acl[k], mp.nstr(Dfull, 7),
      float(Dfull-A), float(DnoT-A), float(Dfirst-A), float(Dnone-A)))
P("C5 2*(log10|Xi'(g_1)| - log10|Xi'(g_200)|) =", mp.nstr(2*(ld[1]-ld[200]), 6), "(note: 254.73);  effective exponent 2*242.38/that =", mp.nstr(2*mpf('242.38')/(2*(ld[1]-ld[200])), 4),
  ";  whole table: 2*(1341.86-213.96)/(2*(l1-l1700)) =", mp.nstr(2*(mpf('1341.86')-mpf('213.96'))/(2*(ld[1]-ld[1700])), 4))
P("    [%.0f s]" % (time.time()-t0))
open(__file__.replace('.py', '.txt'), 'w').write("\n".join(out) + "\n")
