import json, math, sys
import numpy as np
from mpmath import mp, mpf
mp.prec = 200
c = float(sys.argv[1]); f = sys.argv[2]
d = json.load(open(f))
xi = np.array([float(mpf(s)) for s in d["xi"]])
N = len(xi) - 1
L = math.log(c)
j = np.arange(N + 1)
t = 2 * math.pi * j / L
jend = 2 * c * L
print("c = %g, N = %d, modes stored %d; end of the method at mode %.1f; chirp range ends at mode (c^2+1) L = %.1f" % (c, d["N"], N + 1, jend, (c * c + 1) * L))
norm = xi[0] ** 2 + 2 * np.sum(xi[1:] ** 2)
print("share of the squared length in modes above the end: %.3e" % (2 * np.sum(xi[j > jend] ** 2) / norm))
u = np.linspace(0, L / 2, 6001)
def part(lo, hi):
    sel = (j > lo) & (j <= hi)
    return (2 / math.sqrt(L)) * (np.cos(np.outer(u, t[sel])) @ xi[sel])
h = part(jend, N)
# chirp model: cos(2 pi c sinh(2u) + phi0); find the local phase of h by comparing with cos/sin of the chirp phase in windows
th = 2 * math.pi * c * np.sinh(2 * u)
print("   u-range       local fit h = a cos(theta) + b sin(theta), theta = 2 pi c sinh(2u):  amplitude, phase/2pi, share explained")
edges = np.linspace(0.05, L / 2, 11)
for a0, a1 in zip(edges[:-1], edges[1:]):
    s = (u >= a0) & (u < a1)
    A = np.vstack([np.cos(th[s]), np.sin(th[s])]).T
    co = np.linalg.lstsq(A, h[s], rcond=None)[0]
    ex = 1 - np.sum((h[s] - A @ co) ** 2) / np.sum(h[s] ** 2)
    print("   %.3f-%.3f (x = %.2f-%.2f; chirp frequency/4 pi c = %.2f-%.2f): %.3e   %+.3f   %.1f%%" % (a0, a1, math.exp(a0), math.exp(a1), math.cosh(2*a0), math.cosh(2*a1), math.hypot(*co), math.atan2(-co[1], co[0]) / (2 * math.pi), 100 * ex))
