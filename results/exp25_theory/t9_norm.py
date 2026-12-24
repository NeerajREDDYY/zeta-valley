"""Small result: the factor 1 + <t^2>/(8 pi c) in the constant of the zero-error law is the normalisation of F.
F = A Xi G with G = exp(c g(x) + f1(x)) = exp(a2 t^2 + a4 t^4 + ...),  a2 = 1/(16 pi c) + (13/16 + delta/8)/(16 pi^2 c^2),
unit norm (1/2pi) int F^2 = 1  =>  1/A^2 = N2 (1 + 2 a2 <t^2> + (2 a2^2 + 2 a4) <t^4> + ...),  N2 = (1/2pi) int Xi^2, <.> = mean with weight Xi^2.
Prints N2, <t^2>, <t^4> and the predicted ratio K/(N2 C) = 1/(A^2 N2) for several c.  Output: t9_norm.txt
"""
import math, sys
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from common import Xi
mp.mp.dps = 30
out = open("results/exp25_theory/t9_norm.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
f = lambda t: Xi(t, 40) ** 2
pts = [0, 5, 10, 15, 20, 30, 40, 60, 80]
I0 = 2 * mp.quad(f, pts); I2 = 2 * mp.quad(lambda t: t * t * f(t), pts); I4 = 2 * mp.quad(lambda t: t ** 4 * f(t), pts)
N2 = I0 / (2 * mp.pi); m2 = I2 / I0; m4 = I4 / I0
pr("N2 = (1/2pi) int Xi^2 dt = %s   (phase 2: 16 K2 = 0.31975)" % mp.nstr(N2, 12))
pr("<t^2> = %s    <t^4> = %s    <t^2>/(8 pi) = %s" % (mp.nstr(m2, 10), mp.nstr(m4, 10), mp.nstr(m2 / (8 * mp.pi), 8)))
pr("   c      1 + <t^2>/(8 pi c)     with the c^-2 terms (delta = 0)     (delta = 0.65)")
for c in (5, 8, 13, 20, 30, 50, 100):
    first = 1 + m2 / (8 * mp.pi * c)
    def full(delta):
        a2 = 1 / (16 * mp.pi * c) + (mp.mpf(13) / 16 + delta / 8) / (16 * mp.pi ** 2 * c ** 2)
        a4 = 1 / (12 * 256 * mp.pi ** 3 * c ** 3)            # c g(x) = pi c x^2 + pi c x^4/12 + ...
        return 1 + 2 * a2 * m2 + (2 * a2 ** 2 + 2 * a4) * m4
    pr(" %4d      %.6f               %.6f                        %.6f" % (c, float(first), float(full(0)), float(full(0.65))))
