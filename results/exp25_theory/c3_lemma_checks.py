"""Numerical checks of the lemmas used in the proof of Theorem 1 (not part of the proof; a safeguard against algebra slips).
 Lemma 2 (defect):      |F(W,h)| (1+|W|^2) / h^2 stays bounded on the half-lines W = X + i tau, X >= 0.
 Lemma 3 (contraction): lam = |T_W'(c(W))|  satisfies  (ln lam + 2 xi(W-2h)) (1+|W|) / h <= C,   xi = Re asinh(W/2).
 Also: |mu| bounded below, |nu| >= |W|, xi >= asinh(X/2).
Output: c3_lemma_checks.txt"""
import mpmath as mp
mp.mp.dps = 50
out = open("results/exp25_theory/c3_lemma_checks.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def mu(W):
    return 2 * W / (W + mp.sqrt(W * W + 4))
def R1(W, kap):
    S = mp.sqrt(W * W + 4); m = 2 * W / (W + S); mprime = (4 / (S + W)) ** 2 / (2 * S)
    return (-3 * W + 2 * mprime * (m + W * W) + m * (W + kap)) / (2 * m + W * W)
def cfun(W, h, kap):
    return mu(W) + h * R1(W, kap)
def T(W, h, kap, r):
    return (W - h) * (W - 2 * h) / (W * W - h * W - kap * h + r)
Xs = [mp.mpf(x) for x in ("0", "0.001", "0.01", "0.03", "0.1", "0.3", "1", "3", "10", "30", "100", "1000", "100000")]
for kap in (1, 9, 21):
    for tau in ("0.1", "0.5", "1.0", "1.5", "1.9"):
        tau = mp.mpf(tau)
        for h in (mp.mpf("0.01"), mp.mpf("0.0001")):
            worstF = 0; worstL = -mp.inf; minmu = mp.inf; minnu = mp.inf; minxi = mp.inf
            for X in Xs:
                Wp = mp.mpc(X, tau)          # W' = W - 2h  (the point k-1), X >= 0
                W = Wp + 2 * h
                c = cfun(W, h, kap)
                F = T(W, h, kap, c) - cfun(Wp, h, kap)
                worstF = max(worstF, abs(F) * (1 + abs(W) ** 2) / h ** 2)
                lam = abs((W - h) * (W - 2 * h)) / abs(W * W - h * W - kap * h + c) ** 2
                xi = mp.re(mp.asinh(Wp / 2))
                worstL = max(worstL, (mp.log(lam) + 2 * xi) * (1 + abs(Wp)) / h)
                minmu = min(minmu, abs(mu(Wp)))
                nu = -Wp * Wp - mu(Wp)
                minnu = min(minnu, abs(nu) / abs(Wp))
                minxi = min(minxi, xi - mp.asinh(X / 2))
            pr("kappa=%2d tau=%.1f h=%-6s : max |F|(1+|W|^2)/h^2 = %8.3f ; max (ln lam + 2 xi)(1+|W|)/h = %8.3f ; min|mu| = %.4f ; min |nu|/|W| = %.4f ; min(xi - asinh(X/2)) = %.2e"
               % (kap, float(tau), mp.nstr(h, 3), float(worstF), float(worstL), float(minmu), float(minnu), float(minxi)))
