"""Edge task (phase 3 theory helper, 25 December 2026): the true lowest state against the best state of the PROLATE FAMILY.

Idea tested here (see writeup/phase3_edge.md, part A).  The CCM/ACL guess uses the prolate functions psi_0 and psi_4.
The functions psi_8, psi_12, ... cost almost nothing in the norm when they are added with the small weights that are
needed, and each of them has its own wave above the edge.  So take the family
        f = sum_{j>=1} a_j phi_j,     phi_j = psi_{4j}/psi_{4j}(1) - (M_{4j}/M_0) psi_0/psi_0(1)      (zero integral),
and choose the a_j that make the Weil form  sum over zeros |F(gamma)|^2  smallest at fixed norm.  Nothing is fitted
to the true state.  Then compare with the stored true lowest state: ring coefficients (below and above the edge),
values at the zeta zeros, and the eigenvalue.

Exact transform of the window function E(f) (same closed form as model B of phase 2, here for every psi_n):
        B_n(w) = lambda^w H_c(w) m_n(w) - lambda^(-w) Q_n(w),     H_c(w) = sum_{n<c} n^(-w),
        psi_n(z)/psi_n(1) = sum_m p_m z^(2m),   m_n(w) = sum_m p_m/(2m+w),   Q_n(w) = sum_m q_m/(2m+w),
        q_m = p_m sum_{n<c} (n/c)^(2m).
Norm: fixed by the value at t = 0 (phase3_proofs.md, T9.4):  F(0)^2 = Xi(0)^2 / (N2 (1 + <t^2>/(8 pi c) + 0.342/c^2)).
Energy: eps = 2 sum_{gamma>0} |F(gamma)|^2 over the zeros used, plus a tail estimate.

Version 2: the window function is made even (u -> 1/u), so F(gamma) = Re B(rho); and the family has two kinds of members:
   kind A:  psi_{4j} (j >= 1), made zero-integral with psi_0      (they change the valley AND the wave above the edge);
   kind Q:  psi_{4j+2} (j >= 1), made zero-integral with psi_2    (after the symmetrisation only a wave of edge size is
            left of them, in quadrature to the waves of kind A; they cost nothing in the norm).
Members in the order psi_4, psi_6, psi_8, psi_10, ...; "Jmax" = number of members.
Usage: edge_family.py c [Jmax] [path_to_true_state.json] [levels [x_top]]
Output: edge_family_c{c}.txt, .json, .npz; with the word "levels" also edge_levels_c{c}.txt, .npz (zeros of F above the edge
for the true state, the even guess and the family, and the size of the wave on a fine grid).
The environment variable EDGE_TAG (for example _N240) is added to the output names edge_family_c{c}{tag}.*
Memory far below 1 GB; a few minutes at most.
"""
import json, math, sys, time
import numpy as np
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, ctx, acb_mat, arb_mat
import pm

ROOT = ""
c = int(sys.argv[1])
Jmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
path = sys.argv[3] if len(sys.argv) > 3 else None
N2 = 0.319751811962; T2 = 10.20756475
import os
TAG = os.environ.get("EDGE_TAG", "")          # optional tag for the output names, e.g. EDGE_TAG=_N240
out = open(ROOT + "results/exp25_theory/edge_family_c%d%s.txt" % (c, TAG), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
mid = pm.mid
def tomp(z):
    if isinstance(z, arb):
        return mp.mpf(z.str(40, radius=False))
    return mp.mpc(mp.mpf(z.real.str(40, radius=False)), mp.mpf(z.imag.str(40, radius=False)))
mp.mp.dps = 40
t_start = time.time()
mem = [4 + 2 * k for k in range(Jmax)]                    # member indices 4, 6, 8, ...
ns = [0, 2] + mem
# digits: the numbers delta_n need about 0.69 gamma (series) + log10(1/delta_4) + 30 digits
S = pm.setup(c, ns=tuple(ns), extra=max(150, int(0.72 * 2 * math.pi * c) + 15))
g = S["gamma"]; g2 = g * g; gf = float(g.mid()); R = 4 * math.pi * c
lam = arb(c).sqrt(); L = arb(c).log(); Lf = math.log(c)
J = S["J"] + 40
pr("c = %d, gamma = %.4f, edge R = 4 pi c = %.3f, digits %d, series length %d, family: psi_4 ... psi_%d (and psi_0, psi_2 for the zero integral)" % (c, gf, R, S["dps"], J, mem[-1]))
# ---- power series at z = 0, the lattice sums q_m, the numbers delta_n ---------------------------------------------
r2 = [(arb(n) / c) ** 2 for n in range(1, c)]
cols = []
delta = {}
for n in ns:
    chi = S[n]["chi"]
    p = [arb(1)]; prev = arb(0)
    for m in range(J - 1):
        nxt = mid(((arb(2 * m * (2 * m + 1)) - chi) * p[m] + g2 * prev) / arb((2 * m + 2) * (2 * m + 1)))
        prev = p[m]; p.append(nxt)
    tot = arb(0)
    for x in p:
        tot += x
    p = [mid(x / tot) for x in p]
    pw = [arb(1)] * (c - 1); q = []
    for m in range(J):
        s = arb(0)
        for x in pw:
            s += x
        q.append(mid(p[m] * s))
        pw = [mid(x * y) for x, y in zip(pw, r2)]
    S[n]["p"] = p; S[n]["q"] = q
    M1 = arb(0)
    for m in range(J):
        M1 += p[m] / (2 * m + 1)                     # integral over (0,1) of psi/psi(1)
    S[n]["M1"] = mid(M1)
    delta[n] = mid(1 - lam * 2 * M1 / p[0])
    cols.append(p); cols.append(q)
pr("delta_n = 1 - sqrt(c) (integral of psi_n)/psi_n(0):  " + ",  ".join("n=%d: %s" % (n, delta[n].str(8, radius=False)) for n in ns))
pr("kappa_n = chi_n/gamma: " + ", ".join("%.4f" % float((S[n]["chi"] / g).mid()) for n in ns))
PM = arb_mat(J, 2 * len(ns), [cols[k][m] for m in range(J) for k in range(2 * len(ns))])
lnn = [arb(n).log() for n in range(1, c)]
def Bn(w):
    """the transforms B_n(w), n in ns, of the window functions E(psi_n/psi_n(1)); also m_n(w)"""
    iv = [1 / (w + 2 * m) for m in range(J)]
    rr = arb_mat(1, J, [v.real for v in iv]) * PM
    ri = arb_mat(1, J, [v.imag for v in iv]) * PM
    res = acb_mat(1, 2 * len(ns), [acb(rr[0, k], ri[0, k]) for k in range(2 * len(ns))])
    lw = (w * lam.log()).exp()
    H = acb(0)
    for l in lnn:
        H += (-w * l).exp()
    return [lw * H * res[0, 2 * k] - res[0, 2 * k + 1] / lw for k in range(len(ns))], [res[0, 2 * k] for k in range(len(ns))], H
# checks
w0 = acb(arb(0.5), arb(0.37) * g)
Bs, ms, H0 = Bn(w0)
chk = max(abs(complex(tomp(ms[k] / pm.m_over_psi1(S, ns[k], w0))) - 1) for k in range(len(ns)))
pr("check: Mellin transform from the series at 0 against the series at the edge (pm.py), largest relative difference: %.1e" % chk)
M = [S[n]["M1"] for n in ns]
def phi(vals):
    """zero-integral members: psi_n - (M_n/M_0) psi_0 for n = 4j, psi_n - (M_n/M_2) psi_2 for n = 4j+2"""
    return [vals[i] - M[i] / M[ns[i] % 4 // 2] * vals[ns[i] % 4 // 2] for i in range(2, len(ns))]
half = acb(arb(1) / 2)
b_arb = phi(Bn(half)[0])
b = [tomp(x).real for x in b_arb]
pr("values at t = 0, B_j(1/2), relative to j = 1: " + ", ".join("%.3e" % float(b[j] / b[0]) for j in range(Jmax)))
pr("M_n/M_0 or M_n/M_2 (edge-normalised integrals): " + ", ".join("%.3e" % float(tomp(M[i] / M[ns[i] % 4 // 2])) for i in range(2, len(ns))) + "   [3/(64 gamma^2) = %.3e]" % (3 / (64 * gf * gf)))
# ---- zeros ----------------------------------------------------------------------------------------------------------
zs = [line.split()[1] for line in open(ROOT + "data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
zf = np.load(ROOT + "data/zeros_float_100000.npy")
# lowest zero used: where the 30 digits of the zero list are enough (c H_2(tau) < 60), and never above 0.8 R
def H2(tau):
    return math.pi * (math.sqrt(4 - tau * tau) - tau * math.acos(tau / 2))
xmin = 0.0
while c * H2(2 * xmin) > 60 and xmin < 0.8:
    xmin += 0.01
true = None
if path:
    d = json.load(open(path))
    xi_s = d.get("xi", d.get("xi_unit")); eps_true = arb(d.get("smallest_eigenvalue", d.get("eps")))
    xi = [arb(x) for x in xi_s]; N = len(xi) - 1
    ssq = xi[0] ** 2 + 2 * sum((x * x for x in xi[1:]), arb(0))
    nrm = (L * ssq).sqrt()
    tn2 = [(2 * arb.pi() * n / L) ** 2 for n in range(N + 1)]
    def Ftrue(z):
        z2 = z * z
        tot = xi[0] / z
        for n in range(1, N + 1):
            tot += xi[n] * 2 * z / (z2 - tn2[n])
        return 2 * (z * L / 2).sin() * tot / nrm
    F0_true = L * xi[0] / nrm
    ttop = 2 * math.pi * N / Lf
    true = True
    dig_xi = len(xi_s[0].lstrip("-").split("e")[0].replace(".", ""))
    need_xi = -0.5 * float(mp.log10(abs(tomp(delta[4])))) + 4
    true_at_zeros = dig_xi >= need_xi
    pr("true state: %s, N = %d, ring top at %.2f R, eps = %s, F(0)^2/Xi(0)^2 = %.4f" % (path, N, ttop / R, eps_true.str(8, radius=False), float((F0_true ** 2).mid()) / 0.497120778188314 ** 2))
if true and not true_at_zeros:
    pr("   NOTE: the stored vector has %d digits; values of F at the zeros need about %d. So for this state only the ring" % (dig_xi, need_xi))
    pr("   coefficients are used (each is stored with its own exponent); the columns 'true' at the zeros stay empty.")
Tmax = min((60 if c < 30 else 20) * R, 20000.0)          # zeros used for the family
Ttrue = 0.9 * ttop if true else 0.0                       # the stored true state is used only below 0.9 of its ring top
zeros = [arb(z) for z in zs if float(z) > xmin * R and float(z) < Tmax] + [arb(float(z)) for z in zf if z > float(zs[-1]) + 0.1 and z < Tmax]
zfl = np.array([float(z.mid()) for z in zeros])
pr("zeros used: %d, from %.2f R (x_min) to %.2f R" % (len(zeros), zfl[0] / R, zfl[-1] / R))
nf = 1 + T2 / (8 * math.pi * c) + 0.342 / c ** 2
Xi0 = 0.497120778188314
F0 = math.sqrt(Xi0 ** 2 / (N2 * nf))
pr("norm: F(0)^2/Xi(0)^2 = 1/(N2 x %.5f) = %.4f" % (nf, 1 / (N2 * nf)))
# values at the zeros, scaled by 1/b_1 (so that member 1 alone is the frozen guess with F(0) = 1)
t0 = time.time()
nm = len(mem)
BZ = np.zeros((len(zeros), nm), dtype=complex); HZ = np.zeros(len(zeros), dtype=complex); FT = np.zeros(len(zeros))
for k, z in enumerate(zeros):
    Bs, ms, H = Bn(acb(arb(0.5), z))
    ph = phi(Bs)
    for j in range(nm):
        BZ[k, j] = complex(tomp(ph[j] / b_arb[0]))
    HZ[k] = complex(tomp(H))
    if true:
        FT[k] = float((Ftrue(z) / F0_true).mid()) if (true_at_zeros and zfl[k] < Ttrue) else float("nan")
pr("values at the zeros computed in %.1f s" % (time.time() - t0))
hasT = np.isfinite(FT) if true else np.zeros(len(zeros), dtype=bool)
x = zfl / R
above = x > 1
RZ = BZ.real.copy()
pr("the CCM guess is not an even function at the size of the edge waves: median of |Im B_1|/|Re B_1| at the zeros above the edge: %.2f" % (
    np.median(np.abs(BZ[above, 0].imag) / np.abs(BZ[above, 0].real))))
bb = np.array([float(bj / b[0]) for bj in b])                 # Re B_j(1/2) / b_1
d4mp = tomp(delta[4]); d4 = float(d4mp)
# ---- tail beyond the last zero used: top band of the computed zeros, scaled by the weight |H_c(rho)|^2 / (gamma^2 sqrt(1-1/x^2))
nn = np.arange(1, c); lnf = np.log(nn)
def Habs2(gam):
    res = np.zeros(len(gam))
    for i0 in range(0, len(gam), 20000):
        gg = gam[i0:i0 + 20000]
        res[i0:i0 + 20000] = np.abs((np.exp(-1j * np.outer(gg, lnf)) / np.sqrt(nn)).sum(axis=1)) ** 2
    return res
wfun = lambda gam: Habs2(gam) / (gam ** 2 * np.sqrt(1 - (R / gam) ** 2))
top = x > max(1.5, 0.5 * x[-1])
ztail = zf[zf > zfl[-1] + 0.1]
w_top = np.sum(np.abs(HZ[top]) ** 2 / (zfl[top] ** 2 * np.sqrt(1 - 1 / x[top] ** 2)))
w_tail = np.sum(wfun(ztail)) if len(ztail) else 0.0
if len(ztail):
    hlast = np.mean(Habs2(zf[-5000:])); Tend = zf[-1]
    w_tail += hlast * (math.log(Tend / (2 * math.pi)) + 1) / (2 * math.pi * Tend)
tau = w_tail / w_top
pr("tail beyond the last zero used: (energy matrix of the band x > %.1f) x %.4f" % (max(1.5, 0.5 * x[-1]), tau))
K_all = 2 * RZ.T @ RZ
K_top = 2 * RZ[top].T @ RZ[top]
Ktot = K_all + tau * K_top
def solve(Kmat, idx):
    """minimise a^T K a / (b.a)^2 over the members idx (mp arithmetic); weights scaled to a_first = 1; returns weights, energy"""
    n_ = len(idx)
    Km = mp.matrix(n_, n_)
    for i in range(n_):
        for k in range(n_):
            Km[i, k] = mp.mpf(float(Kmat[idx[i], idx[k]]))
    bv = mp.matrix([mp.mpf(float(bb[i])) for i in idx])
    y = mp.lu_solve(Km, bv)
    E = 1 / (bv.T * y)[0]
    return [float(y[i] / y[0]) for i in range(n_)], E
def rho_of(E):
    return float(mp.mpf(F0) ** 2 * E / d4mp)
idxA = [i for i in range(nm) if mem[i] % 4 == 0]
pr("")
pr("  energy matrix of the members psi_4, psi_8, psi_12, ... (edge-normalised, divided by its first entry), and the simple model")
pr("  'symbol = density of zeros on the arcsec circle':  1 on the diagonal, 1/(2 |j-k| ln(4c)) = %.4f/|j-k| off it" % (0.5 / math.log(4 * c)))
for i in idxA:
    pr("     " + "  ".join("%+.4f" % (Ktot[i, k] / Ktot[0, 0]) for k in idxA))
res_K = [[float(Ktot[i, k] / Ktot[0, 0]) for k in idxA] for i in idxA]
pr("")
pr("ENERGIES (rho = eps/delta_4; nothing is fitted to the true state)")
E_raw = (2 * np.sum(np.abs(BZ[:, 0]) ** 2) + tau * 2 * np.sum(np.abs(BZ[top, 0]) ** 2))
pr("  the CCM guess as it is (psi_0, psi_4; not made even):        rho = %8.4f" % rho_of(mp.mpf(E_raw)))
pr("  the same, made even (u -> 1/u):                               rho = %8.4f     [3.317 ln(4c) = %.3f]" % (rho_of(mp.mpf(Ktot[0, 0])), 3.3171 * math.log(4 * c)))
if true:
    rho_true_N = float((eps_true / delta[4]).mid())
    pr("  TRUE lowest state at N = %d:                               rho = %8.4f" % (N, rho_true_N))
res = {"c": c, "members": mem, "delta": {str(n): delta[n].str(12, radius=False) for n in ns}, "rho_guess_raw": rho_of(mp.mpf(E_raw)),
       "rho_guess_even": rho_of(mp.mpf(Ktot[0, 0])), "families": []}
res["K_A_normalised"] = res_K
if true:
    res["rho_true_N"] = rho_true_N; res["N"] = N
fams = []
for k in range(2, len(idxA) + 1):
    fams.append(("A%d" % k, idxA[:k]))
for k in range(2, nm + 1):
    fams.append(("AQ%d" % k, list(range(k))))
best = {"even guess": ([0], [1.0])}
pr("  best states of the family.  'A k' = psi_4 ... psi_4k;  'AQ k' = the first k of psi_4, psi_6, psi_8, psi_10, ...")
for name, idx in fams:
    a, E = solve(Ktot, idx)
    a_nt, E_nt = solve(K_all, idx)
    pr("  %-5s members %-28s rho = %8.4f (no tail %8.4f)  kappa_eff = %.3f   weights: %s" % (
        name, ",".join(str(mem[i]) for i in idx), rho_of(E), rho_of(E_nt), rho_of(E) / 3.3171, " ".join("%+.4f" % v for v in a)))
    best[name] = (idx, a)
    res["families"].append({"name": name, "members": [mem[i] for i in idx], "rho": rho_of(E), "rho_no_tail": rho_of(E_nt), "weights": a})
# ---- ring points --------------------------------------------------------------------------------------------------
pr("")
jtop = int(min((Ttrue if true else 20 * R), 30 * R) * Lf / (2 * math.pi))
ring = list(range(1, jtop + 1))
hi_ring = [j for j in ring if 2 * math.pi * j / Lf >= 1.3 * R]
sel = [j for j in ring if 2 * math.pi * j / Lf < 1.3 * R] + hi_ring[::max(1, int(len(hi_ring) / 1200))]
BR = {}
t0 = time.time()
for j in sel:
    w = acb(arb(0.5), 2 * arb.pi() * j / L)
    ph = phi(Bn(w)[0])
    BR[j] = [(ph[k] / b_arb[0]).real for k in range(nm)]
pr("ring points computed in %.1f s (%d points up to %.1f R)" % (time.time() - t0, len(sel), 2 * math.pi * sel[-1] / Lf / R))
def ringval(j, idx, a):
    num = arb(0); den = 0.0
    for k in range(len(idx)):
        num += BR[j][idx[k]] * arb(a[k]); den += a[k] * bb[idx[k]]
    return num / arb(den)
show = ["A2", "A3", "A4", "AQ3", "AQ5", "AQ%d" % nm]
show = [nme for i, nme in enumerate(show) if nme in best and nme not in show[:i]]
pr("BELOW THE EDGE: extra factor D = ln(state / even guess) at ring points, divided by -ln cos(p/2)  (this is 'delta')")
pr("     x       -ln cos(p/2)   " + ("true state   " if true else "") + "   ".join("%-9s" % nme for nme in show))
rows_below = []
for xx in (0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95):
    j = int(round(xx * R * Lf / (2 * math.pi)))
    if j not in BR or j < 1:
        continue
    xr = 2 * math.pi * j / Lf / R
    pp = math.asin(xr); sh = -math.log(math.cos(pp / 2))
    fro = ringval(j, [0], [1.0])
    line = "  %6.3f    %.5f      " % (xr, sh)
    row = {"x": xr, "shape": sh}
    def lnratio(v):
        r_ = float((v / fro).mid())
        return math.log(r_) if r_ > 0 else float("nan")
    if true:
        row["true"] = lnratio((-1) ** j * xi[j] / xi[0]) / sh
        line += "%8.4f      " % row["true"]
    for nme in show:
        idx, a = best[nme]
        row[nme] = lnratio(ringval(j, idx, a)) / sh
        line += "%8.4f    " % row[nme]
    pr(line); rows_below.append(row)
res["below"] = rows_below
if true:
    pr("")
    pr("ABOVE THE EDGE, ring coefficients mode by mode: true state against the models.")
    pr("  per band of x and model: share of modes with the same sign / sum true^2 over sum model^2 / rms of ln|true/model| (modes where the model is not tiny)")
    bands = [(1.02, 1.1), (1.1, 1.3), (1.3, 1.6), (1.6, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 14.0), (14.0, 30.0)]
    models = ["even guess"] + show
    tv_all = {j: float(((-1) ** j * xi[j] / xi[0]).mid()) for j in sel if j <= N}
    mv_all = {nme: {j: float(ringval(j, best[nme][0], best[nme][1]).mid()) for j in tv_all} for nme in models}
    pr("   band of x    modes   " + "   ".join("%-16s" % nme for nme in models))
    ring_rows = []
    for (lo, hi) in bands:
        js = [j for j in tv_all if lo * R <= 2 * math.pi * j / Lf < hi * R]
        if len(js) < 4:
            continue
        line = "  %5.2f-%5.2f  %4d    " % (lo, hi, len(js))
        tv = np.array([tv_all[j] for j in js]); row = {"lo": lo, "hi": hi, "n": len(js)}
        for nme in models:
            mv = np.array([mv_all[nme][j] for j in js])
            same = np.mean(np.sign(tv) == np.sign(mv))
            ratio = np.sum(tv ** 2) / np.sum(mv ** 2)
            good = np.abs(mv) > 0.3 * np.sqrt(np.mean(mv ** 2))
            rms = np.sqrt(np.mean(np.log(np.abs(tv[good] / mv[good])) ** 2)) if good.any() else float("nan")
            line += "%.2f %.3f %.2f     " % (same, ratio, rms); row[nme] = [float(same), float(ratio), float(rms)]
        pr(line); ring_rows.append(row)
    res["ring_above"] = ring_rows
# ---- the same weights in unit-norm form (to compare with Luekens: xi = k + (0.013/c^2) w8 + (5e-4/c^4) w12 + ...) -----
# inner product of two window functions = F_a(0) F_b(0) + 2 sum over the ring points F_a(t_j) F_b(t_j) (modes below 1.3 R)
bulk = [j for j in sel if 2 * math.pi * j / Lf < 1.3 * R]
Fm = [[tomp(BR[j][k]) for j in bulk] for k in range(nm)]
def ip(u_, v_, u0, v0):
    return u0 * v0 + 2 * mp.fsum(x_ * y_ for x_, y_ in zip(u_, v_))
Gk = mp.matrix(nm, nm)
for i in range(nm):
    for k in range(i, nm):
        Gk[i, k] = Gk[k, i] = ip(Fm[i], Fm[k], mp.mpf(float(bb[i])), mp.mpf(float(bb[k])))
unitfac = [float(mp.sqrt(Gk[k, k] / Gk[0, 0])) for k in range(nm)]            # norm of member k / norm of member 1
pr("")
pr("UNIT-NORM FORM of the weights (to compare with Luekens: true state = k + (0.013/c^2) w8 + (5e-4/c^4) w12 + (3e-5/c^6) w16)")
pr("  norm of the member psi_n (edge-normalised) / norm of psi_4, times gamma^((n-4)/2):  " + ",  ".join(
    "n=%d: %.4f" % (mem[k], unitfac[k] * gf ** ((mem[k] - 4) / 2)) for k in idxA[1:]) + "    [large gamma, n = 8: 1/1.561 = 0.641]")
pr("  overlap of the members with psi_4 (cosine of the angle): " + ", ".join("n=%d: %.1e" % (mem[k], float(Gk[0, k] / mp.sqrt(Gk[0, 0] * Gk[k, k]))) for k in idxA[1:]))
idxQ = [k for k in range(nm) if mem[k] % 4 == 2]
if idxQ:
    pr("  (the quadrature members psi_6, psi_10, ... have only the norm of their edge wave: at most %.0e of the norm of psi_4)" % max(unitfac[k] for k in idxQ))
unit_rows = {}
def unit_line(label, idx, a):
    line = "  %-34s" % label; row = {}
    for n_, pw in ((8, 2), (12, 4), (16, 6)):
        if n_ in mem and mem.index(n_) in idx:
            k = mem.index(n_); v = a[idx.index(k)] / a[0] * unitfac[k] * c ** pw
            line += "  a%d c^%d = %+.5f" % (n_, pw, v); row[str(n_)] = float(v)
    pr(line); unit_rows[label] = row
for nme in show:
    unit_line("family %s (from the energy)" % nme, best[nme][0], best[nme][1])
if true:
    Ft = [mp.mpf(xi[j].str(40, radius=False)) / mp.mpf(xi[0].str(40, radius=False)) * (-1) ** j for j in bulk]
    hk = mp.matrix([ip(Fm[k], Ft, mp.mpf(float(bb[k])), mp.mpf(1)) for k in range(nm)])
    # (only the members psi_4, psi_8, ...: the quadrature members have almost no norm, so they cannot be found this way)
    for name, idx in [("A2", idxA[:2]), ("A3", idxA[:3]), ("A4", idxA[:4])]:
        if len(idx) < int(name[1:]):
            continue
        Gs = mp.matrix(len(idx), len(idx))
        for i in range(len(idx)):
            for k in range(len(idx)):
                Gs[i, k] = Gk[idx[i], idx[k]]
        al = mp.lu_solve(Gs, mp.matrix([hk[i] for i in idx]))
        unit_line("TRUE state projected on %s" % name, idx, [al[i] for i in range(len(idx))])
    nT = ip(Ft, Ft, mp.mpf(1), mp.mpf(1))
    sin2 = 1 - hk[0] ** 2 / (Gk[0, 0] * nT)
    pr("  sin^2 of the angle between the true state and the even guess (ring modes below 1.3 R): %.4e  = %.3e / c^4    [Luekens: 10^-3.8 / c^4 = 1.6e-4 / c^4]" % (float(sin2), float(sin2) * c ** 4))
    unit_rows["sin2_c4"] = float(sin2) * c ** 4
res["unit_norm"] = unit_rows; res["unitfac"] = unitfac
# ---- at the zeros -------------------------------------------------------------------------------------------------
pr("")
pr("AT THE ZETA ZEROS: 2 sum F(gamma)^2 by bands of x, divided by delta_4 (the column sums are rho without the tail)")
def Fmodel(idx, a):
    den = sum(a[k] * bb[idx[k]] for k in range(len(idx)))
    return F0 * (RZ[:, idx] @ np.array(a)) / den
FTn = FT * float(F0_true.mid()) if true else None
bands = [(xmin, 0.9), (0.9, 1.0), (1.0, 1.1), (1.1, 1.3), (1.3, 1.6), (1.6, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 14.0), (14.0, 30.0), (30.0, 120.0)]
models = ["even guess"] + show
pr("     band of x     zeros   " + ("true        " if true else "") + "   ".join("%-10s" % nme for nme in models) + "  arcsec share   mean |H_c(rho)|^2")
tot = {nme: 0.0 for nme in models}; tot["true"] = 0.0
band_rows = []
for (lo, hi) in bands:
    m = (x >= lo) & (x < hi)
    if m.sum() == 0:
        continue
    line = "   %6.2f-%6.2f   %5d   " % (lo, hi, m.sum())
    row = {"lo": lo, "hi": hi, "n": int(m.sum())}
    if true:
        if hasT[m].all():
            e = 2 * np.sum(FTn[m] ** 2) / d4
            tot["true"] += e; line += "%9.4f   " % e; row["true"] = float(e)
        else:
            line += "    -       "
    for nme in models:
        e = 2 * np.sum(Fmodel(*best[nme])[m] ** 2) / d4
        tot[nme] += e; line += "%9.4f    " % e; row[nme] = float(e)
    hi2 = min(hi, x[-1]); lo2 = max(lo, 1.0)
    law = (2 / math.pi) * (math.acos(1 / hi2) - math.acos(1 / lo2)) if hi2 > 1 else 0.0
    line += "   %.4f          %.3f" % (law, np.mean(np.abs(HZ[m]) ** 2))
    pr(line); band_rows.append(row)
pr("   sum over the zeros used:  " + (("%9.4f   " % tot["true"] if tot["true"] > 0 else "    -       ") if true else "") + "    ".join("%9.4f" % tot[nme] for nme in models))
res["bands"] = band_rows
if true and hasT.any():
    pr("")
    pr("ZERO BY ZERO above 1.05 R: true F(gamma) against the models")
    m = (x > 1.05) & hasT
    pr("   (%d zeros, up to %.1f R)" % (m.sum(), zfl[m][-1] / R))
    for nme in models:
        fm = Fmodel(*best[nme])[m]; ft = FTn[m]
        corr = np.sum(fm * ft) / math.sqrt(np.sum(fm ** 2) * np.sum(ft ** 2))
        scale = np.sum(fm * ft) / np.sum(fm ** 2)
        resid = np.sum((ft - fm) ** 2) / np.sum(ft ** 2)
        pr("   %-11s correlation %.4f   best scale true/model %.4f   sum (true - model)^2 / sum true^2 = %.4f" % (nme, corr, scale, resid))
        res.setdefault("zero_by_zero", {})[nme] = [float(corr), float(scale), float(resid)]
    pr("   least-squares weights that describe the TRUE state at the zeros above 1.05 R (to compare with the weights found from the energy):")
    for name, idx in [("guess", [0])] + fams:
        A = RZ[m][:, idx] * F0
        coef, *_ = np.linalg.lstsq(A, FTn[m], rcond=None)
        fit = A @ coef
        resid = np.sum((FTn[m] - fit) ** 2) / np.sum(FTn[m] ** 2)
        den = coef[0]
        pr("     %-5s weights: %s   (overall factor %.4f)   residual %.4f" % (name, " ".join("%+.4f" % (v / den) for v in coef), den * sum((coef[k] / den) * bb[idx[k]] for k in range(len(idx))), resid))
        res.setdefault("lsq", []).append({"name": name, "weights": [float(v / den) for v in coef], "factor": float(den), "resid": float(resid)})
# ---- optional: the positions of the zeros of F above the edge ("levels") and the size of the wave on a fine grid -------
if true and true_at_zeros and len(sys.argv) > 4 and sys.argv[4] == "levels":
    from scipy.special import airy
    from scipy.integrate import cumulative_trapezoid
    lv = open(ROOT + "results/exp25_theory/edge_levels_c%d.txt" % c, "w")
    def prl(*a):
        s_ = " ".join(str(x_) for x_ in a); print(s_, flush=True); lv.write(s_ + "\n")
    x_lo = 1.15
    x_hi = min(0.9 * ttop / R, float(sys.argv[5]) if len(sys.argv) > 5 else 12.0)
    per = 10
    hh = 2 * math.pi / Lf / per
    ts = np.arange(x_lo * R, x_hi * R, hh)
    Gm = np.zeros((len(ts), nm)); FTg = np.zeros(len(ts))
    t0 = time.time()
    for k, t in enumerate(ts):
        z = arb(float(t))
        ph = phi(Bn(acb(arb(0.5), z))[0])
        for j in range(nm):
            Gm[k, j] = float((ph[j] / b_arb[0]).real.mid())
        FTg[k] = float((Ftrue(z) / F0_true).mid())
    prl("c = %d: zeros of F above the edge ('levels'), true state (N = %d) against the even guess and the best states of the family" % (c, N))
    prl("grid: %d points per ring spacing from x = %.2f to %.2f (%d points, %.1f s); zeros by linear interpolation" % (per, x_lo, x_hi, len(ts), time.time() - t0))
    def zeros_of(f):
        sg = np.sign(f); k = np.nonzero(sg[:-1] * sg[1:] < 0)[0]
        return ts[k] - f[k] * hh / (f[k + 1] - f[k])
    def theta_rs(t):
        return t / 2 * np.log(t / (2 * math.pi * math.e)) - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
    def phase_fun(kappa, tmax):
        """continuous Airy phase Phi(Z(t)) of the uniform level formula (copy of t10_levels.py)"""
        ttp = 1 + math.sqrt(1 - kappa / gf)
        def U(tau): return (tau + kappa / (gf * tau)) / 2
        ta = ttp + (np.linspace(0, 1, 200001) ** 2) * (tmax / gf - ttp + 1e-9)
        qa = np.arccosh(np.maximum(U(ta), 1.0))
        za = (gf / 2) * cumulative_trapezoid(qa, ta, initial=0.0)
        def Phi(t):
            tau = np.asarray(t) / gf
            zeta = np.interp(tau, ta, za)
            Z = -(1.5 * zeta) ** (2 / 3)
            ai, _, bi, _ = airy(Z)
            ph_ = np.arctan2(ai, bi)
            k = np.where(Z < -2.0, np.round((zeta + math.pi / 4 - ph_) / math.pi), 0.0)
            return ph_ + math.pi * k
        return Phi
    Phi9 = phase_fun(9.0, x_hi * R * 1.01)
    wrap = lambda r: (r + 0.5) % 1.0 - 0.5
    def rest(tz):
        """measured offset minus the uniform level formula (T10.4, kappa = 9, r0 = 0), in ring spacings"""
        return wrap(theta_rs(tz) / math.pi + 1.5 - Phi9(tz) / math.pi)
    lmodels = ["even guess"] + [nme for nme in ("A2", "AQ3", "AQ%d" % nm) if nme in best]
    fm = {}
    for nme in lmodels:
        idx, a = best[nme]
        fm[nme] = (Gm[:, idx] @ np.array(a)) / sum(a[k] * bb[idx[k]] for k in range(len(idx)))
    zt = zeros_of(FTg); zm = {nme: zeros_of(fm[nme]) for nme in lmodels}
    def pair(za_, zb_):
        """for every zero in za_ the nearest zero in zb_; difference in ring spacings"""
        k = np.clip(np.searchsorted(zb_, za_), 1, len(zb_) - 1)
        near = np.where(np.abs(zb_[k] - za_) < np.abs(zb_[k - 1] - za_), zb_[k], zb_[k - 1])
        return (za_ - near) * Lf / (2 * math.pi)
    lbands = [(1.15, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 14.0), (14.0, 30.0), (30.0, 60.0), (60.0, 120.0)]
    def ms(v):
        v = v[np.abs(v) < 0.5]
        if len(v) < 3:
            return "      -         "
        return "%+.3f+-%.3f(%.2f)" % (np.mean(v), np.std(v) / math.sqrt(len(v)), np.std(v))
    prl("")
    prl("(1) REST of the level formula: (position of the zero of F, in ring spacings) minus the uniform formula (T10.4) with kappa = 9")
    prl("    and r0 = 0. Shown: mean +- error of the mean (scatter of one level). 'edge phase' = (1/2 pi) arctan(pi/(2 ln(t/2 pi))).")
    prl("   band of x     levels   true state          " + "   ".join("%-18s" % nme for nme in lmodels) + "  edge phase")
    lev_rows = []
    for (lo, hi) in lbands:
        mt = (zt >= lo * R) & (zt < hi * R)
        if mt.sum() < 5:
            continue
        line = "  %6.2f-%6.2f   %5d   %s   " % (lo, hi, mt.sum(), ms(rest(zt[mt])))
        row = {"lo": lo, "hi": hi, "n": int(mt.sum()), "rest_true": float(np.mean(rest(zt[mt])))}
        for nme in lmodels:
            mm = (zm[nme] >= lo * R) & (zm[nme] < hi * R)
            line += ms(rest(zm[nme][mm])) + "   "
            row["rest_" + nme] = float(np.mean(rest(zm[nme][mm]))) if mm.sum() else None
        tc = math.sqrt(lo * min(hi, x_hi)) * R
        line += "  %.3f" % (math.atan(math.pi / (2 * math.log(tc / (2 * math.pi)))) / (2 * math.pi))
        prl(line); lev_rows.append(row)
    prl("")
    prl("(2) LEVEL BY LEVEL: zero of the true F minus the nearest zero of the model, in ring spacings: mean +- error (scatter)")
    prl("   band of x     levels   " + "   ".join("%-18s" % nme for nme in lmodels))
    for (lo, hi) in lbands:
        mt = (zt >= lo * R) & (zt < hi * R)
        if mt.sum() < 5:
            continue
        line = "  %6.2f-%6.2f   %5d   " % (lo, hi, mt.sum())
        for nme in lmodels:
            dd = pair(zt[mt], zm[nme])
            line += ms(dd) + "   "
            for row in lev_rows:
                if row["lo"] == lo:
                    row["d_" + nme] = float(np.mean(dd[np.abs(dd) < 0.5]))
        prl(line)
    prl("")
    prl("(3) SIZE OF THE WAVE on the same grid: (sum of F_true^2) / (sum of F_model^2) per band; both with F(0) = 1.")
    prl("    Last columns: ln(t/2 pi) at the middle of the band, and (first column) x ln(t/2 pi).")
    prl("   band of x     " + "   ".join("%-10s" % nme for nme in lmodels) + "   ln(t/2pi)   ratio x ln")
    xg = ts / R
    for (lo, hi) in lbands:
        mg = (xg >= lo) & (xg < hi)
        if mg.sum() < 50:
            continue
        line = "  %6.2f-%6.2f    " % (lo, hi)
        r0_ = None
        for nme in lmodels:
            r_ = np.sum(FTg[mg] ** 2) / np.sum(fm[nme][mg] ** 2)
            r0_ = r_ if r0_ is None else r0_
            line += "%8.4f     " % r_
            for row in lev_rows:
                if row["lo"] == lo:
                    row["size_" + nme] = float(r_)
        om = math.log(math.sqrt(lo * min(hi, x_hi)) * R / (2 * math.pi))
        line += "  %.3f       %.3f" % (om, r0_ * om)
        prl(line)
    res["levels"] = lev_rows
    np.savez(ROOT + "results/exp25_theory/edge_levels_c%d.npz" % c, t=ts, Ftrue=FTg, members=Gm, bb=bb, mem=np.array(mem))
    lv.close()
json.dump(res, open(ROOT + "results/exp25_theory/edge_family_c%d%s.json" % (c, TAG), "w"), indent=1)
np.savez(ROOT + "results/exp25_theory/edge_family_c%d%s.npz" % (c, TAG), zeros=zfl, ReB=RZ, ImB=BZ.imag, H=HZ, Ftrue=(FTn if true else np.zeros(0)), bb=bb, mem=np.array(mem), F0=F0, d4=d4)
pr("total time %.1f s" % (time.time() - t_start))
