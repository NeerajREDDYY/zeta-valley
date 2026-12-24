"""Check of Lemma L2: defect F(W,h) = T(c(W)) - c(W-2h) is O(h^2) on bounded W and O(h^2/|W|^2) for large W.
Prints F/h^2 for h -> 0 at fixed W (should converge), and |F| |W|^2/h^2 for |W| -> infinity (should stay bounded)."""
import mpmath as mp
mp.mp.dps = 60
def mu(W):
    S = mp.sqrt(W * W + 4); return 2 * W / (W + S)
def R1(W, kap):
    S = mp.sqrt(W * W + 4); m = 2 * W / (W + S); d = 4 / (S + W); mp_ = d * d / (2 * S)
    return (-3 * W + 2 * mp_ * (m + W * W) + m * (W + kap)) / (2 * m + W * W)
def F(W, h, kap):
    c = lambda X: mu(X) + h * R1(X, kap)
    A = (W - h) * (W - 2 * h); B = W * W - h * W - kap * h
    return A / (c(W) + B) - c(W - 2 * h)
out = open("results/exp25_theory/p1_defect_orders.txt", "w")
for kap in (1, 9):
    for W in (mp.mpc(0.001, 0.5), mp.mpc(0.3, 1.2), mp.mpc(0.01, 1.8), mp.mpc(1, 1)):
        row = ["%.4e" % float(abs(F(W, mp.mpf(h), kap)) / h**2) for h in (1e-2, 1e-3, 1e-4, 1e-5)]
        s = "kappa=%d W=%s : |F|/h^2 at h=1e-2..1e-5: %s" % (kap, mp.nstr(W, 4), " ".join(row)); print(s); out.write(s + "\n")
    for tau in (0.5, 1.8):
        row = []
        for X in (10, 100, 1e3, 1e4, 1e5):
            W = mp.mpc(X, tau); h = mp.mpf(1e-3)
            row.append("%.3e" % float(abs(F(W, h, kap)) * abs(W)**2 / h**2))
        s = "kappa=%d tau=%.1f : |F| |W|^2/h^2 at Re W = 10..1e5 (h=1e-3): %s" % (kap, tau, " ".join(row)); print(s); out.write(s + "\n")
