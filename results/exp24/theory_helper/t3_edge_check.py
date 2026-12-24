"""Check: psi_n(1)^2 = 2 gamma delta_n (1 + O(1/gamma)) for the L2[-1,1]-normalised prolate functions
(the same statement as h_{n,lambda}(lambda)^2 = 4 pi lambda delta_n in ACL), and the WKB edge value
psi_n(1) = C_n 2^(n+1/2) sqrt(2 pi gamma) e^(-gamma) with psi_n ~ C_n z^n e^(-gamma z^2/2)."""
import math
import sys

sys.path.insert(0, "results/exp24/theory_helper")
from flint import arb

import prolate as P

for c in (5, 13, 50):
    S = P.setup(c, verbose=False)
    g = S["gamma"]
    lam = arb(c).sqrt()
    for n in ("0", "4"):
        E = S[n]
        y1 = P.eval_series(E["p"], arb(1))
        delta = 1 - lam * arb(2).sqrt() * E["d"][0] / E["p"][0]
        print("c = %2d n = %s:  psi(1)^2 / (2 gamma delta_n) = %.5f" % (c, n, float(y1 * y1 / (2 * g * delta))))
