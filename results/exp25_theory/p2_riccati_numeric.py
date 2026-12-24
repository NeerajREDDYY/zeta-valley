"""T6 numeric check of the horizontal-line (minimal solution) picture.
For the true prolate psi_n (n = 0, 4) at cut-off c:
 (1) r_k = m(w_{k+1})/m(w_k), w_k = 1/2 + 2k + i t, against c_k = mu(W_k) + R1(W_k)/gamma, W_k = w_k/gamma;
 (2) the absolute prediction
     ln|m(1/2+i gamma tau)/psi(1)| = -(gamma/2) Re int_{i tau}^{inf} ln mu dW - (5/4) ln tau - ln gamma
                                      -(1/2) Re int_{i tau}^{inf} (R1/mu + 2/W) dW  + O(1/gamma)
     (kappa = chi/gamma exact).  Output: p2_riccati_numeric.txt"""
import sys, math
sys.path.insert(0, "results/exp25_theory")
import mpmath as mp
from flint import acb, arb, ctx
import prolate as P

mp.mp.dps = 30
out = open("results/exp25_theory/p2_riccati_numeric.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def mu(W):
    S = mp.sqrt(W * W + 4); return 2 * W / (W + S)
def R1(W, kap):
    S = mp.sqrt(W * W + 4); m = 2 * W / (W + S); d = 4 / (S + W); mp_ = d * d / (2 * S)
    return (-3 * W + 2 * mp_ * (m + W * W) + m * (W + kap)) / (2 * m + W * W)
def predict(tau, gam, kap):
    f0 = lambda s: mp.re(mp.log(mu(mp.mpc(s, tau))))
    f1 = lambda s: mp.re(R1(mp.mpc(s, tau), kap) / mu(mp.mpc(s, tau)) + 2 / mp.mpc(s, tau))
    I0 = mp.quad(f0, [0, 1, 4, mp.inf]); I1 = mp.quad(f1, [0, 1, 4, mp.inf])
    num = -(gam / 2) * I0 - mp.mpf(5) / 4 * mp.log(tau) - mp.log(gam) - I1 / 2
    p = mp.asin(tau / 2)
    closed = gam - mp.pi * gam * tau / 4 + gam * (mp.cos(p) - 1 + p * mp.sin(p)) - mp.log(mp.sin(p) * mp.cos(p)) / 2 \
        + kap / 4 * mp.log(mp.tan(p / 2)) - mp.log(2 * gam)
    assert abs(num - closed) < 1e-15 * (1 + abs(closed)), (num, closed)
    return closed

for c in [int(x) for x in sys.argv[1:]] or [5, 13, 30]:
    S = P.setup(c, verbose=False)
    gam = S["gamma"]; g = float(gam)
    for n in ("0", "4"):
        E = S[n]; kap = mp.mpf(E["chi"].str(30, radius=False)) / mp.mpf(g)
        psi1 = P.eval_series(E["p"], arb(1))
        pr("c=%d n=%s gamma=%.4f kappa=chi/gamma=%.6f" % (c, n, g, float(kap)))
        for tau in (0.3, 0.8, 1.2, 1.6, 1.8):
            t = arb(tau) * gam
            # (1) ratios
            maxrel = 0.0; kmax = int(4 * g)
            prev = P.mellin_legendre(E["dn"], acb(arb(0.5), t))
            m0 = prev
            worst_k = 0
            for k in range(kmax):
                cur = P.mellin_legendre(E["dn"], acb(arb(0.5) + 2 * (k + 1), t))
                r = complex(cur / prev)
                Wk = mp.mpc((0.5 + 2 * k) / g, tau)
                ck = complex(mu(Wk) + R1(Wk, kap) / g)
                rel = abs(r - ck) / abs(ck)
                if rel * g * g > maxrel:
                    maxrel = rel * g * g; worst_k = k
                prev = cur
            lhs = float((abs(m0) / abs(psi1)).log())
            rhs = float(predict(mp.mpf(tau), mp.mpf(g), kap))
            pr("  tau=%.2f: max_k |r_k-c_k|/|c_k| * gamma^2 = %.3f (at k=%d);  ln|m/psi(1)| exact = %.6f  predicted = %.6f  diff*gamma = %.4f"
               % (tau, maxrel, worst_k, lhs, rhs, (lhs - rhs) * g))
