"""Edge task 2, part B: which shape of the extra factor do the closed models of phase3_edge.md (section E7) give?

Section E7:  ln A(v) = - sum_{k>=1} c_k v^k,  where c_k are the Fourier coefficients of ln sigma on the unit circle,
ln sigma(theta) = c_0 + 2 sum_k c_k cos(k theta).  Below the edge v = -tan^2(p/2) and D = ln A.
  shape 1, cos(p/2)^(-delta):   c_k = delta/(2k) for every k      (c_2/c_1 = 1/2, c_3/c_1 = 1/3)
  shape 2, (cos p)^(-delta/4):  c_k = delta/(2k) for odd k only   (c_2/c_1 = 0,   c_3/c_1 = 1/3)
Model 1 of E7:  sigma = Lam - ln|1 - v|,  Lam = ln(4c) - 2S/H  (1.93 to 1.98 for every c).
The plain symbol (T11):  sigma = ln(4c) - ln|1 - v|.
This script computes c_1, c_2, c_3 of these two closed models (a Fourier integral, nothing else).
Output: edge2_shape_model.txt.   Run: PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge2_shape_model.py   (1 second)
"""
import math
import numpy as np
D = "results/exp25_theory/"
out = open(D + "edge2_shape_model.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
def mangoldt(k):
    for p in range(2, k + 1):
        if k % p == 0:
            m = k
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0
def lam_of(c):
    H = sum(1.0 / n for n in range(1, c))
    S = sum((1.0 / n) * sum(mangoldt(k) / k for k in range(2, c) if n * k < c) for n in range(1, c))
    return math.log(4 * c) - 2 * S / H
M = 1 << 20
th = (np.arange(M) + 0.5) * 2 * math.pi / M          # midpoints: the logarithmic point at theta = 0 is never hit
lg = -np.log(np.abs(2 * np.sin(th / 2)))             # -ln|1 - v| on the circle
def coef(Lam):
    f = np.log(Lam + lg)
    return [float(np.mean(f * np.cos(k * th))) for k in (1, 2, 3)]
pr("SHAPE OF THE EXTRA FACTOR IN THE CLOSED MODELS of phase3_edge.md, section E7 (FORMAL models; this is only their arithmetic)")
pr("shape 1 = cos(p/2)^(-delta): c_2/c_1 = 0.500, c_3/c_1 = 0.333;   shape 2 = (cos p)^(-delta/4): c_2/c_1 = 0, c_3/c_1 = 0.333")
pr("")
pr("    c     model 1: Lam   delta = 2 c_1   c_2/c_1   c_3/c_1    |  plain symbol ln(4c):  delta   c_2/c_1   c_3/c_1")
r1 = []; r2 = []
for c in (5, 8, 13, 20, 30, 50, 100):
    L1 = lam_of(c); a = coef(L1); b = coef(math.log(4 * c))
    r1.append(a[1] / a[0]); r2.append(b[1] / b[0])
    pr("  %4d      %.3f         %.3f        %.3f     %.3f      |                        %.3f    %.3f     %.3f" % (
        c, L1, 2 * a[0], a[1] / a[0], a[2] / a[0], 2 * b[0], b[1] / b[0], b[2] / b[0]))
pr("")
pr("So both closed models give a shape between the two simple forms, nearer to shape 1: c_2/c_1 = %.2f to %.2f (model 1) and" % (min(r1), max(r1)))
pr("%.2f to %.2f (plain symbol), almost the same for every c.  For the family calculation and the true states see the files" % (min(r2), max(r2)))
pr("edge2_family_c*.txt (table 'THE SHAPE as a power series').")
out.close()
