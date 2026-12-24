"""T7: the measured ground state above the edge R = 4 pi c.  Read-only use of stored runs and of data/zeros_3000.txt.
For a stored ground state (unit vector xi_j on the ring points t_j = 2 pi j/L):
   F(z) = 2 sin(zL/2) [ xi_0/z + sum_j xi_j 2z/(z^2 - t_j^2) ] / sqrt(L * ssq)           (convention of experiment 24)
 (a) e_k^2 = F(gamma_k)^2 at the zeta zeros; share of eps below x*R against the arcsine law (2/pi) arccos(1/x);
 (b) real zeros of F (sign changes on a fine grid) between R and X*R, against
        (number of zeta zeros) - 2c (q cosh q - sinh q),   cosh q = X      (deficit rate arccosh(t/R)/(2 pi));
 (c) the envelope of F:  local maximum of |F(t)| t between consecutive zeros of F, in units of sqrt(eps*R... ) (see output);
 (d) how many zeta zeros have a zero of F within 0.1 of the mean gap.
Usage: t7_ground.py c path_to_run.json [Xmax]
"""
import json, sys, math
import numpy as np
from flint import arb, ctx

c = int(sys.argv[1]); path = sys.argv[2]; Xmax = float(sys.argv[3]) if len(sys.argv) > 3 else 6.0
d = json.load(open(path))
xi_s = d.get("xi", d.get("xi_unit")); eps_s = d.get("smallest_eigenvalue", d.get("eps"))
digits = max(len(x) for x in xi_s[:3])
ctx.prec = int(3.33 * digits) + 64
xi = [arb(x) for x in xi_s]; N = len(xi) - 1
L = arb(c).log(); eps = arb(eps_s)
ssq = xi[0] ** 2 + 2 * sum(x * x for x in xi[1:])
nrm = (L * ssq).sqrt()
tn2 = [(2 * arb.pi() * n / L) ** 2 for n in range(N + 1)]
R = 4 * math.pi * c
def F(z):
    z = arb(z); z2 = z * z
    tot = xi[0] / z
    for n in range(1, N + 1):
        tot += xi[n] * 2 * z / (z2 - tn2[n])
    return 2 * (z * L / 2).sin() * tot / nrm
zeros = [float(line.split()[1]) for line in open("data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
zs = [line.split()[1] for line in open("data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
out = open("results/exp25_theory/t7_ground_c%d_N%d.txt" % (c, N), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
pr("c = %d, N = %d, R = 4 pi c = %.3f, ring top t_N = %.1f = %.2f R, eps = %s, file %s" % (c, N, R, 2 * math.pi * N / math.log(c), 2 * math.pi * N / math.log(c) / R, eps.str(6, radius=False), path))
feps = lambda v: float((v * v / eps).mid())
# (a) shares
# zeros below 0.85 R are left out: their weight is below 1e-4 of eps (experiment 28), and our list of zeros has too few
# digits to evaluate F there (F is 1e-30 or less of its slope)
e2 = np.array([feps(F(g)) if float(g) > 0.85 * R else 0.0 for g in zs])        # F(gamma)^2 / eps
tot = 2 * e2.sum()
pr("(a) 2 * sum over the zeros from 0.85 R to the 3000th zero of F(gamma)^2 / eps = %.5f  (zeros up to %.0f = %.1f R)" % (tot, zeros[-1], zeros[-1] / R))
pr("     x      share below x R (measured)   arcsine law (2/pi) arccos(1/x)   difference")
za = np.array(zeros)
for x in (0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.35, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0):
    if x * R > zeros[-1]:
        break
    sh = 2 * e2[za < x * R].sum()
    law = 2 / math.pi * math.acos(1 / x) if x > 1 else 0.0
    pr("   %5.2f        %.5f                     %.5f                      %+.4f" % (x, sh, law, sh - law))
# (b), (c), (d): fine grid between 0.9 R and Xmax R
t0, t1 = 0.9 * R, min(Xmax * R, zeros[-1])
step = 2 * math.pi / math.log(c) / 24
grid = np.arange(t0, t1, step)
vals = np.array([float((F(t) / eps.sqrt()).mid()) for t in grid])
sgn = np.sign(vals)
idx = np.nonzero(sgn[1:] * sgn[:-1] < 0)[0]
fz = grid[idx] - vals[idx] * step / (vals[idx + 1] - vals[idx])      # zeros of F (linear interpolation)
pr("(b) real zeros of F against the deficit rate.  N_F = zeros of F in (R, X R); N_zeta = zeta zeros there; deficit = 2c (q cosh q - sinh q)")
pr("     X      N_F     N_zeta    N_zeta - N_F    predicted deficit    Nyquist count L (X-1) R / 2 pi")
for X in (1.1, 1.25, 1.5, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
    if X * R > t1:
        break
    nF = int(((fz > R) & (fz < X * R)).sum()); nz = int(((za > R) & (za < X * R)).sum())
    q = math.acosh(X)
    pr("   %5.2f   %5d    %5d       %5d           %7.1f              %7.1f" % (X, nF, nz, nz - nF, 2 * c * (q * math.cosh(q) - math.sinh(q)), math.log(c) * (X - 1) * R / (2 * math.pi)))
pr("(c), (d) by bands of x = t/R:  matched = zeta zeros with a zero of F within 0.1 mean gap;")
pr("     mean over zeta zeros of w = F(gamma)^2 t^2/(eps R)   [arcsine law predicts mean of w * (zero density) = (2/pi)/sqrt(1-1/x^2) / 2];")
pr("     env = mean of the local maxima of F(t)^2 t^2/(eps R) between consecutive zeros of F")
pr("   band of x        zeta zeros  matched   share matched   1 - deficit/density   mean w    mean w * density * 2 * (pi/2) sqrt(1-1/x^2)   env     mean w / env")
bands = [(1.0, 1.1), (1.1, 1.25), (1.25, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 4.0), (4.0, 6.0), (6.0, 8.0), (8.0, 12.0), (12.0, 20.0)]
for (a, b) in bands:
    if a * R >= t1:
        break
    b = min(b, t1 / R)
    sel = (za > a * R) & (za < b * R)
    if sel.sum() == 0:
        continue
    zz = za[sel]; ww = e2[sel] * zz ** 2 / R
    gaps = 2 * math.pi / np.log(zz / (2 * math.pi))
    dist = np.array([np.min(np.abs(fz - g)) if len(fz) else 9e9 for g in zz])
    matched = int((dist < 0.1 * gaps).sum())
    xm = zz / R
    dens = np.log(zz / (2 * math.pi)) / (2 * math.pi)
    qq = np.arccosh(xm)
    pred_matched = float(np.mean(1 - (qq / (2 * math.pi)) / dens))
    norm = float(np.mean(ww * dens * 2 * (math.pi / 2) * np.sqrt(1 - 1 / xm ** 2)))
    # envelope
    env = []
    fsel = fz[(fz > a * R) & (fz < b * R)]
    for i in range(len(fsel) - 1):
        m = (grid > fsel[i]) & (grid < fsel[i + 1])
        if m.any():
            env.append(np.max(vals[m] ** 2 * grid[m] ** 2) / R)
    envm = float(np.mean(env)) if env else float("nan")
    pr("   %5.2f - %5.2f     %5d     %5d      %.3f            %.3f             %.4f        %.4f                                 %.4f   %.4f" % (
        a, b, int(sel.sum()), matched, matched / sel.sum(), pred_matched, float(ww.mean()), norm, envm, float(ww.mean()) / envm))
