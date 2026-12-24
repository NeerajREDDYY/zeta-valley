"""Referee 2, check D: the identity C_k = I_k + T_k, the sum rule and the shares, recomputed from a STORED ground state
(results/exp28/runs/gs_c13_N240.json: xi_j, eps, L as decimal strings). No eigenvalue computation is made here.
Own code: F from formula (eq:F) of the note, zeros of zeta below 4 pi c from mpmath.zetazero (high precision),
zeros above from data/zeros_float_100000.npy (double precision; enough there, F is not near a zero)."""
import sys, json, time
import numpy as np
from mpmath import mp, mpf, mpc, pi, sqrt, asin, acos, log, exp, cos, sin, zeta, gamma, zetazero, im, re, diff, findroot

out = []
def P(*a):
    s = " ".join(str(x) for x in a)
    print(s); sys.stdout.flush(); out.append(s)
t0 = time.time()
M = int(sys.argv[1]) if len(sys.argv) > 1 else 20000        # number of zeta zeros used in the sums

def load(path):
    d = json.load(open(path))
    xi = [mpf(s) for s in d['xi_unit']]
    return d, xi

mp.dps = 150
d, xi = load('results/exp28/runs/gs_c13_N240.json')
c, N = d['cutoff'], d['N']
L = mpf(d['L']); eps = mpf(d['eps'])
P("D0 state c=%d N=%d: len(xi)=%d, L - ln c = %s, eps = %s" % (c, N, len(xi), mp.nstr(L - log(mpf(c)), 3), mp.nstr(eps, 15)))
norm = xi[0]**2 + 2*sum(x*x for x in xi[1:])
P("D0 xi_0^2 + 2 sum_{j>=1} xi_j^2 =", mp.nstr(norm, 20), " (if not 1, the stored vector is rescaled below)")
sc = sqrt(norm); xi = [x/sc for x in xi]
tau = [2*pi*j/L for j in range(N+1)]
tau2 = [t*t for t in tau]
xi2 = [x*x for x in xi]
sqL = sqrt(L)
def F(z):
    s = xi[0]/z
    z2 = z*z
    for j in range(1, N+1):
        s += xi[j]*2*z/(z2 - tau2[j])
    return 2*sin(z*L/2)/sqL*s
F0 = sqL*xi[0]
P("D0 F(0) = sqrt(L) xi_0 =", mp.nstr(F0, 12), "; F(tau_3)/(-sqrt(L) xi_3) =", mp.nstr(F(tau[3]*(1+mpf(10)**-60))/(-sqL*xi[3]), 12))

# ---- first zero: z_1, C_1, I_1
g1 = im(zetazero(1))
z1 = findroot(F, g1, tol=mpf(10)**-240, maxsteps=30)
P("D1 z_1 - gamma_1 =", mp.nstr(z1-g1, 12), ";  (z_1-gamma_1)/eps =", mp.nstr((z1-g1)/eps, 10), " (note, Table zeros: 6996.0; stored error 1.97202234987503e-55)")
C1 = 2*z1**2*F(g1)**2/(eps*(z1**2 - g1**2))
I1 = xi2[0] + 2*sum(xi2[j]*z1**2/(z1**2 - tau2[j]) for j in range(1, N+1))
P("D1 C_1 (left side of the identity) =", mp.nstr(C1, 14), " (note: 1.0698395240)")
P("D1 I_1 =", mp.nstr(I1, 14), " (note: 1.0660664052)")

# ---- the sum over the zeros
mp.dps = 90
xi = [+x for x in xi]; tau2 = [+t for t in tau2]; sqL = +sqL; L = +L; eps = +eps
edge = 4*pi*c
zf = np.load('data/zeros_float_100000.npy')
nlow = int(np.sum(zf < float(edge)))
P("D2 zeta zeros below 4 pi c = %s: %d ;  zeros used in all: %d (largest %.3f)" % (mp.nstr(edge, 8), nlow, M, zf[M-1]))
gam = [im(zetazero(k)) for k in range(1, nlow+1)] + [mpf(float(v)) for v in zf[nlow:M]]
P("    largest |mpmath zero - stored double| below the edge: %.2e" % max(abs(float(gam[k]) - zf[k]) for k in range(nlow)))
F2 = []
for k, gk in enumerate(gam):
    F2.append(F(gk)**2)
F2 = [v/eps for v in F2]                               # shares of single positive zeros (times 2 for the pair)
S = 2*sum(F2)
sT = 1 - S
T = gam[-1]
P("D2 sum rule: 2 sum_{k<=M} F(gamma_k)^2/eps =", mp.nstr(S, 12), "; missing share above T=%s: %s ; arcsec law (2/pi)arcsin(4 pi c/T) = %s ; 8c/T = %s" % (
    mp.nstr(T, 8), mp.nstr(sT, 6), mp.nstr(2/pi*asin(edge/T), 6), mp.nstr(8*c/T, 6)))
P("D2 all shares positive:", all(v >= 0 for v in F2), "; share below 4 pi c:", mp.nstr(2*sum(F2[:nlow]), 6), " (stored closed_form_check: 0.1128)")
for X in ('1.5', '2', '3', '5', '10', '20'):
    lim = mpf(X)*edge
    s = 2*sum(v for v, gk in zip(F2, gam) if gk <= lim)
    P("    sigma(X=%s) = %s ; arcsec law %s ; diff %+.4f" % (X, mp.nstr(s, 6), mp.nstr(2/pi*acos(1/mpf(X)), 6), float(s - 2/pi*acos(1/mpf(X)))))

# ---- the far tail for a FINITE matrix: above the top of the lattice F(t) ~ (2 sin(tL/2)/sqrt L) S/t, S = sum_j xi_j
Ssum = xi[0] + 2*sum(xi[1:])
Kjump = 2*Ssum**2/(pi*L*eps)                           # predicted: 1 - sigma(T) = Kjump (ln(T/2pi)+1)/T  for T >> tau_N
tauN = 2*pi*N/L
P("D2b top of the lattice tau_N = %s (X = %s);  S = sum xi_j = %s;  K_jump = 2 S^2/(pi L eps) = %s;  8c = %s" % (
    mp.nstr(tauN, 6), mp.nstr(tauN/edge, 4), mp.nstr(Ssum, 6), mp.nstr(Kjump, 6), 8*c))
acc = mpf(0); idx = 0
for Tm in [tauN*f for f in (mpf('0.5'), 1, 2, 4, 8, 16, 30)]:
    if Tm > T: break
    while idx < len(gam) and gam[idx] <= Tm:
        acc += 2*F2[idx]; idx += 1
    miss = 1 - acc
    P("    T = %s (%s tau_N): 1 - sigma = %s ;  arcsec law %s ;  ratio %s ;  jump formula K_jump (ln(T/2pi)+1)/T = %s ;  ratio %s" % (
        mp.nstr(Tm, 6), mp.nstr(Tm/tauN, 3), mp.nstr(miss, 6), mp.nstr(2/pi*asin(edge/Tm), 6), mp.nstr(miss/(2/pi*asin(edge/Tm)), 4),
        mp.nstr(Kjump*(log(Tm/(2*pi))+1)/Tm, 6), mp.nstr(miss/(Kjump*(log(Tm/(2*pi))+1)/Tm), 4)))

def Tk(k, zk):
    s = 2*sum(v/(gk*gk - zk*zk) for i, (v, gk) in enumerate(zip(F2, gam)) if i != k-1)
    tail = Kjump*(log(T/(2*pi)) + mpf(1)/3)/(3*T**3)   # finite-matrix tail: d sigma = Kjump ln(t/2pi)/t^2 dt above T
    return zk*zk*s, zk*zk*tail
T1, tail1 = Tk(1, z1)
P("D3 T_1 (sum over %d zeros) = %s ; tail estimate = %s ; total = %s (note: 0.0037731188)" % (M, mp.nstr(T1, 12), mp.nstr(tail1, 3), mp.nstr(T1+tail1, 12)))
P("D3 C_1 - I_1 - T_1 =", mp.nstr(C1 - I1 - T1 - tail1, 4), "  (without the tail estimate: %s)" % mp.nstr(C1 - I1 - T1, 4))
P("D3 closed form (1-x_1^2)^(-1/2) - 1 =", mp.nstr(1/sqrt(1-(g1/edge)**2) - 1, 8), "; ratio T_1/closed form =", mp.nstr((T1+tail1)/(1/sqrt(1-(g1/edge)**2) - 1), 6))
# other zeros: T_k, I_k, the closed form of C_k against I_k + T_k (z_k replaced by gamma_k where the error is negligible)
P("D4 k, x_k, I_k, T_k, I_k+T_k, closed form I_k+(1-x^2)^(-1/2)-1, rel. error of the closed form")
for k in (5, 10, 20, 30, 36, 40, 45, 50):
    gk = gam[k-1]
    zk = findroot(F, gk, tol=mpf(10)**-80, maxsteps=40)
    x = gk/edge
    Ik = xi2[0] + 2*sum(xi2[j]*zk**2/(zk**2 - tau2[j]) for j in range(1, N+1))
    Tk_, tl = Tk(k, zk)
    Ck = Ik + Tk_ + tl
    Cleft = 2*zk**2*F2[k-1]/(zk**2 - gk**2)
    cf = Ik + 1/sqrt(1-x*x) - 1
    P("    %3d  x=%s  I=%s  T=%s  I+T=%s  left side=%s  closed=%s  rel.err=%+.4f%%  (z-g=%s)" % (k, mp.nstr(x, 4), mp.nstr(Ik, 8), mp.nstr(Tk_+tl, 8), mp.nstr(Ck, 9),
        mp.nstr(Cleft, 9), mp.nstr(cf, 8), float((cf-Ck)/Ck*100), mp.nstr(zk-gk, 3)))
P("    [%.0f s]" % (time.time()-t0))

# ---- the factor at t = 4c for the N=480 state (Table 'next', column c=13)
mp.dps = 120
d, xi = load('results/exp28/runs/gs_c13_N480.json')
N = d['N']; L = mpf(d['L'])
norm = xi[0]**2 + 2*sum(x*x for x in xi[1:]); xi = [x/sqrt(norm) for x in xi]
tau2 = [(2*pi*j/L)**2 for j in range(N+1)]; sqL = sqrt(L)
def xiR(s): return s*(s-1)/2*pi**(-s/2)*gamma(s/2)*zeta(s)
def Xi(t): return re(xiR(mpc(mpf(1)/2, t)))
gfun = lambda x: 2*pi*(x*asin(x) + sqrt(1-x*x) - 1)
f1 = lambda x: -mpf(9)/2*log(cos(asin(x)/2)) - log(cos(asin(x)))/2
for s_ in (1, 4, 8, 10):
    t = mpf(s_)*c
    G = (F(t)/(sqL*xi[0]))/(Xi(t)/Xi(0))
    x = t/(4*pi*c)
    P("D5 c=13 N=480, t/c=%d: ln G = %s ; ln G - c g - f_1 = %s  (note, Table next: 0.00062, 0.01053, 0.05424, 0.1194)" % (s_, mp.nstr(log(G), 10), mp.nstr(log(G) - c*gfun(x) - f1(x), 5)))
P("    [%.0f s]" % (time.time()-t0))
open(__file__.replace('.py', '.txt'), 'w').write("\n".join(out) + "\n")
