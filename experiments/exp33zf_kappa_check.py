"""My own implementation of the helper's size formula kappa_n(c), written from the formula in the report only."""
import math
import numpy as np

def M(c, chi=lambda n: 1, nmax=4000):
    tot = math.log(4 * c)
    for n in range(2, nmax + 1):
        if not chi(n):
            continue
        Xn = n * n / (2 * math.sqrt(n * n - 1))
        un = math.acosh(Xn)
        u = un + np.linspace(0, 40, 40001)
        f = (2 / math.pi) * np.log(2 * c * np.cosh(u) / n ** 2) / np.cosh(u)
        tot += 0.5 / n * float(np.sum((f[1:] + f[:-1]) / 2) * (u[1] - u[0]))
    return tot

def kappa(n, c, chi=lambda n: 1):
    return math.log(c * (1 + n ** -2)) / M(c, chi)

chi4 = lambda n: n % 2
chi3 = lambda n: 0 if n % 3 == 0 else 1
chi12 = lambda n: 1 if n % 12 in (1, 5, 7, 11) else 0
chi8 = lambda n: n % 2
chi5 = lambda n: 0 if n % 5 == 0 else 1
chi7 = lambda n: 0 if n % 7 == 0 else 1
print("zeta n = 2: " + ", ".join("c = %g: %.3f" % (c, kappa(2, c)) for c in (2.5, 3, 5, 6, 7, 8, 9, 10, 11, 13, 16, 20)))
print("zeta c = 7: " + ", ".join("n = %d: %.3f" % (n, kappa(n, 7)) for n in (2, 3, 4, 5)))
print("zeta c = 2.25: " + ", ".join("n = %d: %.3f" % (n, kappa(n, 2.25)) for n in (2, 3, 4, 5, 6, 7)))
print("chi3 d = 6.5 (c = 19.5), n = 2: %.3f;  chi4 d = 6.5 (c = 26), n = 3: %.3f;  chi7 (c = 45.5), n = 2: %.3f;  chi12 (c = 78), n = 5: %.3f;  chi5 (c = 32.5), n = 2: %.3f;  chi8 (c = 52), n = 3: %.3f"
      % (kappa(2, 19.5, chi3), kappa(3, 26, chi4), kappa(2, 45.5, chi7), kappa(5, 78, chi12), kappa(2, 32.5, chi5), kappa(3, 52, chi8)))
print("chi4 d = 2.25 (c = 9), n = 3: %.3f;  chi4 d = 2.75 (c = 11), n = 5: %.3f;  chi4 d = 1.625 (c = 6.5), n = 9, 11, 13: %.3f, %.3f, %.3f"
      % (kappa(3, 9, chi4), kappa(5, 11, chi4), kappa(9, 6.5, chi4), kappa(11, 6.5, chi4), kappa(13, 6.5, chi4)))
print("L2 factor 1/sum (2/(pi n)) arcsin(1/n) = %.4f" % (1 / sum(2 / (math.pi * n) * math.asin(1 / n) for n in range(1, 2000001))))
