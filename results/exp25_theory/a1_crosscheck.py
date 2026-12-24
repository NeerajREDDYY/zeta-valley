"""Cross-check of a1_certify.py against the earlier helper's independent model-A numbers (Legendre route, t3_c13.json)."""
import sys, json
sys.path.insert(0, "results/exp25_theory")
import mpmath as mp
from flint import arb, acb, ctx
import a1_certify as C
import prolate as P
from common import Xi
c = 13
d = json.load(open("results/exp24/theory_helper/t3_c13.json"))
S = P.setup(c, verbose=False)
ctx.prec = 1200
gamma = 2 * arb.pi() * c
mus = {}
for n in ("0", "4"):
    chi = S[n]["chi"]
    mus[n] = C.frobenius(gamma, chi, ctx.prec)
mu = lambda n, w: C.mellin(*mus[n], w)
one = acb(1)
mc = lambda w: mu("4", one) * mu("0", w) - mu("0", one) * mu("4", w)
Mh = lambda w: w * (w - 1) / 2 * (-(w / 2) * arb.pi().log()).exp() * (w / 2).gamma()
half = acb(arb(1) / 2)
ref_new = abs(complex(mc(half) / Mh(half)))
A0 = float(d["rows"][0]["A_re"]); ref_old = abs(A0) / float(Xi(0))
for row in d["rows"][4::40]:
    t = row["t"]
    w = acb(arb(1) / 2, arb(t))
    new = mp.log(abs(complex(mc(w) / Mh(w)))) - mp.log(ref_new)
    old = mp.log(abs(mp.mpc(row["A_re"], row["A_im"])) / abs(Xi(t))) - mp.log(ref_old)
    print("t=%8.3f  ln G_A new (Frobenius) = %.12f   old (Legendre, t3) = %.12f   diff = %.1e" % (t, new, old, new - old))
