"""Referee check E (light, read-only): the two predictions for c = 100 that the note registers at l.597,
against the run that finished while the report was being written
(results/exp31/runs/zeros_c100_N924.json, stored 25 December 03:53).  No matrix, no eigenvalue is computed here.
Also: the zero-by-zero law ("P1, no fitted number" of results/exp25_theory/t7_lastzero.py) redone with the
eigenvalue of the run instead of the assumed one."""
import json, math
import numpy as np
from mpmath import mp, mpf, mpc, zeta, loggamma, log, pi, exp, log10, re
mp.dps = 30
d = json.load(open('results/exp31/runs/zeros_c100_N924.json'))
rows = d['rows']; eps = mpf(d['eps']); c = 100
print('E1 eps_N: log10 = %.4f ;  first error = %s ;  (z_1-gamma_1)/eps_N = %s   (registered: 11642.5 ; recipe of Table large (ii): 11643.24)'
      % (float(log10(eps)), mp.nstr(mpf(rows[0]['delta']), 11), mp.nstr(mpf(rows[0]['delta'])/eps, 9)))
print('   measured C_1 = %s , I_1 = %s' % (rows[0]['C_meas'][:12], rows[0]['I'][:12]))
last = None; first_bad = None
for r in rows:
    g = float(r['gamma'][:25]); rel = float(abs(mpf(r['delta'])) / (2*math.pi/math.log(g/(2*math.pi))))
    if rel < 0.01: last = (int(r['k']), g, rel)
    else: first_bad = (int(r['k']), g, rel); break
print('E2 last zero with error below 1%% of a gap before the first miss: zero %d at %.1f (error/gap %.4f); first miss: zero %d at %.1f (%.4f)'
      % (last + first_bad))
print('   registered (closed form, Zs = 1.5): zero 840 at 1231.7 ;  "P1, no fitted number" in t7_lastzero.txt: zero 835 at 1225.9')
for k in range(833, 843):
    r = rows[k-1]; g = float(r['gamma'][:25])
    print('      zero %d  %.3f  error/gap = %.4f' % (k, g, float(abs(mpf(r['delta']))/(2*math.pi/math.log(g/(2*math.pi))))))
# P1 with the eigenvalue of the run
K2 = 0.01998448825
def g_(x): return 2*math.pi*(x*math.asin(x) + math.sqrt(1-x*x) - 1)
def log10dXi2(gam):
    s = mpc(0.5, gam)
    lx = log(abs(s*(s-1)/2)) + re(-s/2*log(pi) + loggamma(s/2)) + log(abs(zeta(s, derivative=1)))
    return 2*float(lx/log(10))
def p1(log10eps, tol=0.01):
    last = None
    for r in rows:
        gf = float(r['gamma'][:25]); x = gf/(4*math.pi*c)
        if x >= 1: break
        if x < 0.9: last = (int(r['k']), gf); continue
        p = math.asin(x)
        lg = 9*math.log10(math.cos(p/2)) - 2*c*g_(x)/math.log(10) + math.log10(1 + 10.2*math.cos(p)/gf**2)
        le = log10eps + math.log10(16*K2/gf) + lg - log10dXi2(gf)
        if le > math.log10(tol*2*math.pi/math.log(gf/(2*math.pi))): return last
        last = (int(r['k']), gf)
    return last
for name, le in (('eps of the run', float(log10(eps))), ('eps assumed in t7_lastzero (log10 = -529.29)', -529.29)):
    a = p1(le)
    print('E3 zero-by-zero law (P1) with %s: last zero %d at %.1f' % (name, a[0], a[1]))
