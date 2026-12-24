"""T7: uniform approximations of the prolate Mellin transform through the turning point tau = 2 (t = 4 pi c),
tested against the exact values.  For w = 1/2 + i gamma tau, s = (w+e)/2, sinh(zeta) = s/gamma:
  exact      N = m_n(w) / ( psi_n(1) (1/2) Gamma(s) (2/gamma)^s ) = sum_j beta_j I_{s+j}(gamma)        (statement A4)
  (U0) N ~ B0(y1) I_s(gamma),                      y1 = e^(-zeta)
  (U1) N ~ b0 I_s(gamma) + b1 I_{s+1}(gamma),      b1 = (B0(y1) - B0(y2))/(y1 - y2), b0 = B0(y1) - b1 y1, y2 = -e^(zeta)
       B0(y) = (1-y)^((kappa-1-2e)/4) (1+y)^(-(kappa+1+2e)/4)
  (UA') the same with the exact characteristic angle, cos(th) = (tau + kappa/(gamma tau))/2, turning point tau_tp = 1 + sqrt(1 - kappa/gamma):
       |m_n|/psi_n(1) ~ (sqrt(pi)/(2 gamma)) |Z|^(1/4) (|sin th| tau/2)^(-1/2) sqrt(Ai(Z)^2 + Bi(Z)^2),  (4/3) Z^(3/2) = gamma * integral of th from tau to tau_tp
  (UA) |m_n|/psi_n(1) ~ (sqrt(pi)/(2 gamma)) |Z|^(1/4) |sin p cos p|^(-1/2) |tan(p/2)|^(kappa/4) sqrt(Ai(Z)^2 + Bi(Z)^2),
       (2/3) Z^(3/2) = gamma (cos p - theta sin p) for tau < 2;  (2/3)(-Z)^(3/2) = gamma (q cosh q - sinh q), cosh q = tau/2, for tau > 2.
Prints ln|exact| - ln|approx| for each.  Output: t7_uniform.txt
"""
import sys
sys.path.insert(0, "results/exp25_theory")
import mpmath as mp
from flint import acb, arb, ctx
import pm

mp.mp.dps = 30
out = open("results/exp25_theory/t7_uniform.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def tomp(z):
    return mp.mpc(mp.mpf(z.real.str(40, radius=False)), mp.mpf(z.imag.str(40, radius=False)))

def B0(y, kap, e):
    return (1 - y) ** ((kap - 1 - 2 * e) / 4) * (1 + y) ** (-(kap + 1 + 2 * e) / 4)

def airy_modulus_form(tau, gam, kap):
    tau = mp.mpf(tau)
    if tau < 2:
        p = mp.asin(tau / 2); th = mp.pi / 2 - p
        Z = (mp.mpf(3) / 2 * gam * (mp.cos(p) - th * mp.sin(p))) ** (mp.mpf(2) / 3)
        amp = (mp.sin(p) * mp.cos(p)) ** (-0.5) * mp.tan(p / 2) ** (kap / 4)
    elif tau == 2:
        return mp.sqrt(mp.pi) / (2 * gam) * (gam / 2) ** (mp.mpf(1) / 6) * 2 * mp.airyai(0)
    else:
        q = mp.acosh(tau / 2)
        Z = -(mp.mpf(3) / 2 * gam * (q * mp.cosh(q) - mp.sinh(q))) ** (mp.mpf(2) / 3)
        amp = (mp.sinh(q) * mp.cosh(q)) ** (-0.5)
    M = mp.sqrt(mp.airyai(Z) ** 2 + mp.airybi(Z) ** 2)
    return mp.sqrt(mp.pi) / (2 * gam) * abs(Z) ** 0.25 * amp * M

def airy_shifted(tau, gam, kap):
    """(UA'): Airy form with the exact characteristic angle  cos(th) = (tau + kappa/(gamma tau))/2  (turning point tau_tp = 1 + sqrt(1 - kappa/gamma))."""
    tau = mp.mpf(tau); kh = kap / gam
    ttp = 1 + mp.sqrt(1 - kh)
    u = lambda x: (x + kh / x) / 2
    if tau < ttp:
        I = mp.quad(lambda x: mp.acos(min(u(x), mp.mpf(1))), [tau, ttp])
        Z = (mp.mpf(3) / 4 * gam * I) ** (mp.mpf(2) / 3)
        sn = mp.sqrt(max(1 - u(tau) ** 2, mp.mpf(0)))
    else:
        I = mp.quad(lambda x: mp.acosh(max(u(x), mp.mpf(1))), [ttp, tau])
        Z = -(mp.mpf(3) / 4 * gam * I) ** (mp.mpf(2) / 3)
        sn = mp.sqrt(max(u(tau) ** 2 - 1, mp.mpf(0)))
    if sn == 0:
        return mp.mpf(0)
    M = mp.sqrt(mp.airyai(Z) ** 2 + mp.airybi(Z) ** 2)
    return mp.sqrt(mp.pi) / (2 * gam) * abs(Z) ** 0.25 * (sn * tau / 2) ** (-0.5) * M

taus = (0.5, 1.0, 1.6, 1.8, 1.9, 1.95, 1.98, 1.995, 2.0, 2.02, 2.05, 2.1, 2.2, 2.5, 3.0, 4.0, 6.0)
cs = [float(x) for x in sys.argv[1:]] or [13, 50, 100]
for c in cs:
    S = pm.setup(c, ns=(0, 1, 4), verbose=False)
    g = S["gamma"]; gam = mp.mpf(g.str(40, radius=False))
    pr("c = %g, gamma = %.4f" % (c, float(g)))
    for n in (0, 1, 4):
        e = n % 2
        kap = mp.mpf(S[n]["chi"].str(40, radius=False)) / gam
        pr("  n = %d, kappa = %.6f :   tau   ln|m/psi(1)| exact    exact-(U0)   exact-(U1)   exact-(UA)   exact-(UA')   |m| t / psi(1)   floor law (1-4/tau^2)^(-1/4)" % (n, float(kap)))
        for tau in taus:
            w = acb(arb(0.5), g * arb(tau))
            s = (w + e) / 2
            ex = pm.m_over_psi1(S, n, w)
            pref = s.gamma() * ((2 / g).log() * s).exp() / 2
            Is = tomp(acb(g).bessel_i(s) * pref); Is1 = tomp(acb(g).bessel_i(s + 1) * pref)
            exm = tomp(ex)
            smp = mp.mpc(mp.mpf(s.real.str(30, radius=False)), mp.mpf(s.imag.str(40, radius=False)))
            zeta = mp.asinh(smp / gam)
            y1 = mp.exp(-zeta); y2 = -mp.exp(zeta)
            u0 = B0(y1, kap, e) * Is
            b1 = (B0(y1, kap, e) - B0(y2, kap, e)) / (y1 - y2); b0 = B0(y1, kap, e) - b1 * y1
            u1 = b0 * Is + b1 * Is1
            ua = airy_modulus_form(tau, gam, kap)
            uas = airy_shifted(tau, gam, kap)
            fl = "%10.5f" % float((1 - 4 / mp.mpf(tau) ** 2) ** -0.25) if tau > 2 else "         -"
            mt = float(abs(exm) * tau * gam)
            pr("            %5.3f   %14.6f   %+10.5f   %+10.5f   %+10.5f   %+10.5f   %s   %s" % (
                tau, float(mp.log(abs(exm))), float(mp.log(abs(exm / u0))), float(mp.log(abs(exm / u1))), float(mp.log(abs(exm) / ua)),
                float(mp.log(abs(exm) / uas)), ("%10.5f" % mt) if mt < 1e6 else "  %8.2e" % mt, fl))
