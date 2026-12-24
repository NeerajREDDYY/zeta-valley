"""Law (7) of noteD at the first zero for a few cut-offs (no matrix; closed form only)."""
import math, sys
import mpmath as mp
sys.path.insert(0, "results/exp24/theory_helper")
from common import Xi
mp.mp.dps = 50
g1 = [mp.mpf(l.split()[1]) for l in open("data/zeros_3000.txt") if l.strip() and not l.startswith("#")][0]
h = mp.mpf(10) ** -20
dXi = (Xi(g1 + h, 60) - Xi(g1 - h, 60)) / (2 * h)
K16, T2 = 0.31975181, 10.207565
def g(x): return 2 * math.pi * (x * math.asin(x) + math.sqrt(1 - x * x) - 1)
def f1(x):
    p = math.asin(x); return -4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))
def law(c, C):
    x = float(g1) / (4 * math.pi * c)
    return K16 * C / (float(g1) * float(dXi) ** 2 * math.exp(2 * c * g(x) + 2 * f1(x)))
C0 = 1 + T2 / float(g1) ** 2
for c in (13, 50, 67, 250, 1e6):
    print("c = %g  law with C0: %.5g   with C = 1.063: %.5g" % (c, law(c, C0), law(c, 1.063)))
