"""T6: symbolic checks for the Riccati (ratio) form of the Mellin recurrence.
Backward map: r_{k-1} = A'/(r_k + B'), A' = (W-h)(W-2h), B' = W^2 - h W - kappa h  (W = w/gamma, h = 1/gamma).
Minimal root mu(W) = 1 - exp(-2 zeta), W = 2 sinh(zeta).  Approximant c = mu + h R1.
Defect F(W,h) = T(c(W)) - c(W-2h).  Claims: F = O(h^2) for bounded W, F = O(h^2 V^2) for V = 1/W -> 0."""
import sympy as sp

W, h, k, V = sp.symbols('W h kappa V')
S = sp.sqrt(W**2 + 4)
mu = (W / 2) * (S - W)          # minimal root
nu = -(W / 2) * (S + W)
print("root check:", sp.simplify(mu**2 + W**2 * mu - W**2), sp.simplify(mu + nu + W**2), sp.simplify(mu * nu + W**2))
mup = sp.diff(mu, W)
R1 = (-3 * W + 2 * mup * (mu + W**2) + mu * (W + k)) / (2 * mu + W**2)
R1s = sp.simplify(R1)
print("R1 =", R1s)
c = lambda X: mu.subs(W, X) + h * R1.subs(W, X)
Ap = (W - h) * (W - 2 * h)
Bp = W**2 - h * W - k * h
F = Ap / (c(W) + Bp) - c(W - 2 * h)
# series in h at a sample W
for Wv in [sp.Rational(1, 3) + sp.I * sp.Rational(3, 2), sp.Rational(2) + sp.I / 2, sp.I * sp.Rational(1, 2) + sp.Rational(1, 10)]:
    ser = sp.series(F.subs({W: Wv, k: 9}), h, 0, 3).removeO()
    print("W=%s: coeff h^0 = %s, h^1 = %s, h^2 = %s" % (Wv, sp.N(ser.coeff(h, 0), 8), sp.N(ser.coeff(h, 1), 8), sp.N(ser.coeff(h, 2), 8)))
# large W: substitute W = 1/V, expand in V and h
FV = F.subs(W, 1 / V)
ser = sp.series(sp.series(FV, h, 0, 4).removeO(), V, 0, 4).removeO()
ser = sp.expand(sp.simplify(ser))
print("double series of F at W=oo (V=1/W):")
for a in range(4):
    for b in range(4):
        cf = sp.simplify(ser.coeff(h, a).coeff(V, b))
        if cf != 0:
            print("  h^%d V^%d : %s" % (a, b, cf))
# large-W expansion of R1
print("R1 at large W:", sp.series(R1.subs(W, 1 / V), V, 0, 4))
