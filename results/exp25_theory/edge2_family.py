"""Edge task 2 (phase 3 theory helper, 25 December 2026): the family calculation with FREE edge-layer members.

What is new against edge_family.py.  The smooth family (prolate functions psi_4, psi_6, ..., psi_16 under the map E) has
the same side waves for every member (the common factor H_c).  Here each point u = lambda/n, n = 1 ... c-1, gets its
own free "edge-layer" functions, and the sum over the zeta zeros is minimised over all weights.  Nothing is fitted to
the true state.

The new members are honest functions on the window [1/lambda, lambda], with an elementary exact transform:
   causal member at n (lives on u <= lambda/n):       g(u) = u^(1/2) Re or Im of (n u/lambda)^alpha,      alpha = a - i s,
        B(w) = [ lambda^w n^-w - lambda^-w (n/c)^alpha ] / (alpha + w)
   anti-causal member at n >= 2 (lives on lambda/n <= u <= lambda):   g(u) = u^(1/2) Re or Im of (n u/lambda)^(-alpha'),  alpha' = a + i s,
        B(w) = [ lambda^w n^-alpha' - lambda^w n^-w ] / (w - alpha')
On the line w = 1/2 + it each is a bump of width a around t = s (a "Lorentzian"), times the phase of the point lambda/n.
All states are made even (u -> 1/u): F(t) = Re B(1/2 + it).  For a divisor n of c the anti-causal member at n is the
mirror image of a causal member at c/n, so it is left out.
Centres s: from x_low R upwards, equally spaced in the slow phase of the edge wave (step E2_DPHI radians; this is
1.44 x E2_DPHI in t at the edge and grows like x^2), never more than 0.35 s, up to 0.3 of the highest zero used.  Width a = 0.75 x step.
The new members have a size of the edge wave only, so they do not change the norm or F(0) (relative change e^(-2 pi c)).

Energy: 2 sum over ALL zeta zeros up to the highest stored one (the smooth members are zero at the few zeros deep in the
valley that edge_family.py left out), plus the same tail estimate as edge_family.py.  The weights are found from the
energy matrix (computed in pieces, so the memory stays small), with a small penalty on the size of the new weights
(see the text printed with the table).  Families:
   S       = the smooth family of edge_family.py (7 members)
   S+M     = S and the edge-layer members at the end of the window itself (n = 1)
   S+M+P   = and the members at lambda/n for prime powers n
   S+M+P+O = and the members at all other n          ("all")
   S+P, S+P+O = smooth and side members, but no members at the end of the window

Usage:  edge2_family.py c state.json
Environment: E2_DPHI_MAIN (0.5), E2_DPHI_SIDE (1.0), E2_XLOW (0.85), E2_MU (list of penalties), E2_MU_REF (0.03), E2_TAG
Added for the fourth task (defaults leave every earlier run unchanged): E2_SKIP_O=1 (no members at the n that are not prime
powers; saves memory), E2_SMAXX (highest centre of the new members in units of R; default 0.3 x highest zero used),
E2_XCUT, E2_XSOLVE (tests of the tail rule, see the code), and a stored file of smooth members with MORE members is reused.
Input (read only): edge_family_c{c}.npz, edge_levels_c{c}.npz (smooth members and the true state at the zeros and on the fine grid).
Output: edge2_family_c{c}{tag}.txt, .json
Memory below 1 GB, a few minutes.
"""
import json, math, sys, time, os
import numpy as np
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, ctx, acb_mat, arb_mat
import pm
from scipy.linalg.blas import dsyrk
from scipy.linalg.lapack import dposv
from scipy.integrate import cumulative_trapezoid

D = "results/exp25_theory/"
c = int(sys.argv[1]); path = sys.argv[2]
DPM = float(os.environ.get("E2_DPHI_MAIN", "0.5")); DPS = float(os.environ.get("E2_DPHI_SIDE", "1.0"))
XLOW = float(os.environ.get("E2_XLOW", "0.85")); TAG = os.environ.get("E2_TAG", "")
Jmax = int(os.environ.get("E2_JMAX", "7"))          # number of smooth members psi_4, psi_6, ... (7 = up to psi_16)
N2 = 0.319751811962; T2 = 10.20756475
out = open(D + "edge2_family_c%d%s.txt" % (c, TAG), "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")
mid = pm.mid
def tomp(z):
    if isinstance(z, arb):
        return mp.mpf(z.str(40, radius=False))
    return mp.mpc(mp.mpf(z.real.str(40, radius=False)), mp.mpf(z.imag.str(40, radius=False)))
mp.mp.dps = 40
t_start = time.time()
mem = [4 + 2 * k for k in range(Jmax)]
ns = [0, 2] + mem
# ---------------------------------------------------------------------------------------------------------------------
# 1. the smooth members (same code as edge_family.py): series, transforms, values at t = 0 and at the ring points
# ---------------------------------------------------------------------------------------------------------------------
S = pm.setup(c, ns=tuple(ns), extra=max(150, int(0.72 * 2 * math.pi * c) + 15))
g = S["gamma"]; g2 = g * g; gf = float(g.mid()); R = 4 * math.pi * c
lam = arb(c).sqrt(); L = arb(c).log(); Lf = math.log(c)
J = S["J"] + 40
pr("c = %d, gamma = %.4f, edge R = 4 pi c = %.3f; smooth members psi_4 ... psi_%d; steps of the centres: main %.2f, side %.2f rad; lowest centre %.2f R" % (c, gf, R, mem[-1], DPM, DPS, XLOW))
r2 = [(arb(n) / c) ** 2 for n in range(1, c)]
cols = []
for n in ns:
    chi = S[n]["chi"]
    p = [arb(1)]; prev = arb(0)
    for m in range(J - 1):
        nxt = mid(((arb(2 * m * (2 * m + 1)) - chi) * p[m] + g2 * prev) / arb((2 * m + 2) * (2 * m + 1)))
        prev = p[m]; p.append(nxt)
    tot = arb(0)
    for x_ in p:
        tot += x_
    p = [mid(x_ / tot) for x_ in p]
    pw = [arb(1)] * (c - 1); q = []
    for m in range(J):
        s_ = arb(0)
        for x_ in pw:
            s_ += x_
        q.append(mid(p[m] * s_))
        pw = [mid(x_ * y_) for x_, y_ in zip(pw, r2)]
    M1 = arb(0)
    for m in range(J):
        M1 += p[m] / (2 * m + 1)
    S[n]["M1"] = mid(M1)
    cols.append(p); cols.append(q)
PM = arb_mat(J, 2 * len(ns), [cols[k][m] for m in range(J) for k in range(2 * len(ns))])
lnn = [arb(n).log() for n in range(1, c)]
def Bn(w):
    iv = [1 / (w + 2 * m) for m in range(J)]
    rr = arb_mat(1, J, [v.real for v in iv]) * PM
    ri = arb_mat(1, J, [v.imag for v in iv]) * PM
    res = acb_mat(1, 2 * len(ns), [acb(rr[0, k], ri[0, k]) for k in range(2 * len(ns))])
    lw = (w * lam.log()).exp()
    H = acb(0)
    for l in lnn:
        H += (-w * l).exp()
    return [lw * H * res[0, 2 * k] - res[0, 2 * k + 1] / lw for k in range(len(ns))]
Mi = [S[n]["M1"] for n in ns]
def phi(vals):
    return [vals[i] - Mi[i] / Mi[ns[i] % 4 // 2] * vals[ns[i] % 4 // 2] for i in range(2, len(ns))]
b_arb = phi(Bn(acb(arb(1) / 2)))
nm = len(mem)
bb = np.array([float(tomp(b_arb[j] / b_arb[0]).real) for j in range(nm)])
jring = list(range(1, int(1.3 * R * Lf / (2 * math.pi)) + 1))
t0 = time.time()
BR = {}
for j in jring:
    ph = phi(Bn(acb(arb(0.5), 2 * arb.pi() * j / L)))
    BR[j] = [(ph[k] / b_arb[0]).real for k in range(nm)]
pr("smooth members at %d ring points below 1.3 R computed in %.1f s (setup %.1f s)" % (len(jring), time.time() - t0, t0 - t_start))
# true state: ring coefficients
d = json.load(open(path))
xi_s = d.get("xi", d.get("xi_unit")); eps_true = arb(d.get("smallest_eigenvalue", d.get("eps")))
xi = [arb(x_) for x_ in xi_s]; Ntrue = len(xi) - 1
# ---------------------------------------------------------------------------------------------------------------------
# 2. the zeros: stored smooth members, weights of the tail
# ---------------------------------------------------------------------------------------------------------------------
def smooth_at(tvals, exact=None):
    res_ = np.zeros((len(tvals), nm))
    for k_, tv in enumerate(tvals):
        zz_ = arb(exact[k_]) if (exact is not None and exact[k_] is not None) else arb(float(tv))
        ph_ = phi(Bn(acb(arb(0.5), zz_)))
        for j_ in range(nm):
            res_[k_, j_] = float((ph_[j_] / b_arb[0]).real.mid())
    return res_
Z = np.load(D + "edge_family_c%d.npz" % c)
memst = [int(v) for v in Z["mem"]]
zst = Z["zeros"]; F0_rule = float(Z["F0"]); d4 = float(Z["d4"])
zstr = [line.split()[1] for line in open("data/zeros_3000.txt") if line.strip() and not line.startswith("#")]
zall = np.array([float(z_) for z_ in zstr])
zf = np.load("data/zeros_float_100000.npy")
TMAX = float(os.environ.get("E2_TMAX", "0"))             # use zeros up to this height (default: as stored by edge_family.py)
have_all = all(m in memst for m in mem) and TMAX <= zst[-1] + 1
Gm_own = None
if have_all:
    ci = [memst.index(m) for m in mem]
    ReB_st = Z["ReB"][:, ci]; zuse = zst
    assert np.allclose(Z["bb"][ci], bb, rtol=1e-7, atol=1e-30), "stored members do not match"
else:
    # more smooth members or more zeros than edge_family.py stored: compute the smooth members here (same formulas), keep them in a file
    Tm = max(TMAX, zst[-1] + 1e-6)
    zs_s = [z_ for z_ in zstr if zst[0] - 1e-7 < float(z_) <= Tm]
    zs_f = [float(z_) for z_ in zf if z_ > float(zstr[-1]) + 0.1 and z_ <= Tm]
    zuse = np.array([float(z_) for z_ in zs_s] + zs_f)
    assert np.allclose(zuse[:len(zst)], zst[:len(zuse)]), "the zero lists do not match"
    cache = D + "edge2_smooth_c%d_J%d_T%d.npz" % (c, Jmax, int(Tm))
    if not os.path.exists(cache):
        # fourth task: a stored file with MORE smooth members (same zeros) can be used; its first columns are the same members
        import glob
        nJ = lambda p_: int(p_.split("_J")[-1].split("_")[0])
        big = sorted([p_ for p_ in glob.glob(D + "edge2_smooth_c%d_J*_T%d.npz" % (c, int(Tm))) if nJ(p_) > Jmax], key=nJ)
        if big:
            cache = big[0]
            pr("smooth members: the first %d members of the stored file %s are used" % (nm, cache))
    if os.path.exists(cache):
        Cc = np.load(cache); ReB_st = Cc["ReB"][:, :nm]; Gm_own = Cc["grid"][:, :nm] if Cc["grid"].size else Cc["grid"]
        assert [int(v) for v in Cc["mem"][:nm]] == mem and ReB_st.shape == (len(zuse), nm)
    else:
        t0 = time.time()
        prev_ = None                 # fourth task: a stored file with the same members and FEWER zeros is extended, not computed again
        for p_ in glob.glob(D + "edge2_smooth_c%d_J%d_T*.npz" % (c, Jmax)):
            Cp = np.load(p_)
            if len(Cp["zeros"]) < len(zuse) and np.allclose(Cp["zeros"], zuse[:len(Cp["zeros"])]) and (prev_ is None or len(Cp["zeros"]) > len(prev_["zeros"])):
                prev_ = {k_: Cp[k_] for k_ in ("zeros", "ReB", "grid")}
        n0_ = len(prev_["zeros"]) if prev_ is not None else 0
        ex_ = zs_s + [None] * len(zs_f)
        ReB_st = smooth_at(zuse[n0_:], ex_[n0_:])
        if n0_:
            ReB_st = np.vstack([prev_["ReB"], ReB_st]); Gm_own = prev_["grid"]
            pr("smooth members: %d zeros taken from a stored file, %d zeros computed now" % (n0_, len(zuse) - n0_))
        else:
            lv_ = D + "edge_levels_c%d.npz" % c
            Gm_own = smooth_at(np.load(lv_)["t"]) if (os.path.exists(lv_) and os.environ.get("E2_NOGRID", "0") == "0") else np.zeros((0, nm))
        np.savez(cache, ReB=ReB_st, grid=Gm_own, mem=np.array(mem), zeros=zuse)
        pr("smooth members psi_4 ... psi_%d computed at %d zeros (up to %.1f R) and on the fine grid in %.0f s (kept in %s)" % (mem[-1], len(zuse), zuse[-1] / R, time.time() - t0, cache))
    ci7 = [k_ for k_, m in enumerate(mem) if m in memst]
    n_ = min(len(zst), len(zuse))
    dif = np.max(np.abs(ReB_st[:n_, ci7] - Z["ReB"][:n_, [memst.index(mem[k_]) for k_ in ci7]])) / np.max(np.abs(Z["ReB"][:n_, 0]))
    pr("check against the members stored by edge_family.py (%d members, %d zeros): largest difference / largest value = %.1e" % (len(ci7), n_, dif))
# E2_XCUT: use only the zeros below XCUT x R (a test of how much the result depends on the highest zero used)
XCUT = float(os.environ.get("E2_XCUT", "0"))
if XCUT:
    keep_ = zuse <= XCUT * R
    zuse = zuse[keep_]; ReB_st = ReB_st[keep_]
low = zall[zall < zuse[0] - 0.05]; nlow = len(low)
gam = np.concatenate([low, zuse]); nz = len(gam)
RZ = np.vstack([np.zeros((nlow, nm)), ReB_st])
# The zeros deep in the valley.  edge_family.py left them out because the zero list has 30 digits and a smooth member is
# there the small difference of large numbers.  Members with a high number (psi_40 and up) are NOT small there any more, so
# the zeros are computed here again with 90 digits (mpmath) and the members are evaluated at them.  E2_LOWZ=0 switches it off.
LOWZ = os.environ.get("E2_LOWZ", "1") != "0"
if nlow and LOWZ:
    t0 = time.time()
    mp.mp.dps = 90
    lowstr = []
    for k_ in range(nlow):
        z_ = mp.findroot(mp.siegelz, mp.mpf(zstr[k_]))
        assert abs(z_ - mp.mpf(zstr[k_])) < mp.mpf(10) ** -28
        lowstr.append(mp.nstr(z_, 85))
    moved = mp.nstr(mp.mpf(lowstr[0]) + mp.mpf(10) ** -70, 85)
    mp.mp.dps = 40
    RZ[:nlow] = smooth_at(low, lowstr)
    # how exact: the same value with the zero moved by 1e-70 (shows the size of the error from the digits of the zero)
    chk = smooth_at(low[:1], [moved])
    pr("smooth members at the %d zeros deep in the valley (below %.2f): computed with 85-digit zeros in %.1f s; psi_4 at the first zero %.3e, with the zero moved by 1e-70: change %.1e" % (
        nlow, zuse[0], time.time() - t0, RZ[0, 0], abs(chk[0, 0] - RZ[0, 0])))
elif nlow:
    pr("smooth members at the %d zeros deep in the valley: taken as zero (E2_LOWZ=0)" % nlow)
FTn = np.full(nz, np.nan)
if Z["Ftrue"].size:
    n_ = min(len(zst), len(zuse)); FTn[nlow:nlow + n_] = Z["Ftrue"][:n_]
x = gam / R
nn = np.arange(1, c); lnf = np.log(nn)
def Habs2(gm_):
    res = np.zeros(len(gm_))
    for i0 in range(0, len(gm_), 20000):
        gg = gm_[i0:i0 + 20000]
        res[i0:i0 + 20000] = np.abs((np.exp(-1j * np.outer(gg, lnf)) / np.sqrt(nn)).sum(axis=1)) ** 2
    return res
wfun = lambda gm_: Habs2(gm_) / (gm_ ** 2 * np.sqrt(1 - (R / gm_) ** 2))
top = x > max(1.5, 0.5 * x[-1])
ztail = zf[zf > gam[-1] + 0.1]
w_top = np.sum(Habs2(gam[top]) / (gam[top] ** 2 * np.sqrt(1 - 1 / x[top] ** 2)))
w_tail = np.sum(wfun(ztail)) if len(ztail) else 0.0
if len(ztail):
    hlast = np.mean(Habs2(zf[-5000:])); Tend = zf[-1]
    w_tail += hlast * (math.log(Tend / (2 * math.pi)) + 1) / (2 * math.pi * Tend)
tau = w_tail / w_top
wrow = np.where(top, math.sqrt(1 + tau), 1.0)
# E2_XSOLVE (a test of the tail rule): the minimisation sees only the zeros below XSOLVE x R (with its own tail rule on
# its own top band), and the energy of the state it finds is then counted with ALL zeros of the list.  The zeros between
# XSOLVE and the end of the list are "held out": the minimiser cannot use them, so the second number is an honest value.
XSOLVE = float(os.environ.get("E2_XSOLVE", "0"))
if XSOLVE:
    sel2 = x <= XSOLVE
    top2 = sel2 & (x > max(1.5, 0.5 * XSOLVE))
    w_top2 = np.sum(Habs2(gam[top2]) / (gam[top2] ** 2 * np.sqrt(1 - 1 / x[top2] ** 2)))
    w_tail2 = w_tail + np.sum(wfun(gam[~sel2]))
    tau2 = w_tail2 / w_top2
    wrow2 = np.where(top2, math.sqrt(1 + tau2), 1.0) * sel2
pr("zeros used: %d (the first %d are deep in the valley), up to %.1f R; tail factor %.4f on the band x > %.1f" % (
    nz, nlow, x[-1], tau, max(1.5, 0.5 * x[-1])))
if XSOLVE:
    pr("HELD-OUT TEST: the minimisation sees only the %d zeros below %.0f R (tail factor %.4f on its band x > %.1f); the energy is then counted with all %d zeros" % (
        int(sel2.sum()), XSOLVE, tau2, max(1.5, 0.5 * XSOLVE), nz))
rho_true = float((eps_true / arb(Z["d4"].item())).mid()) if False else None
# rho of the true state from the stored json of edge_family (same delta_4)
fam_old = json.load(open(D + "edge_family_c%d.json" % c))
rho_true = fam_old.get("rho_true_N"); rho_even_old = fam_old["rho_guess_even"]
if d4 > 1e-290:                    # fourth task: the state given on the command line may be another one than edge_family.py used
    rho_state_ = float(eps_true.mid()) / d4
    if rho_true is None or abs(rho_state_ / rho_true - 1) > 1e-6:
        pr("note: rho of the state given here (matrix %d) is %.4f; edge_family.py had used a state with rho = %s.  'true' below means the state given here," % (Ntrue, rho_state_, rho_true))
        pr("      except in the tables at the zeta zeros and on the fine grid, which still use the state of edge_family.py.")
        rho_true = rho_state_
rho_AQ7_old = ([f["rho"] for f in fam_old["families"] if f["name"] == "AQ%d" % Jmax] + [float("nan")])[0]
# ---------------------------------------------------------------------------------------------------------------------
# 3. the new members
# ---------------------------------------------------------------------------------------------------------------------
SMAXX = float(os.environ.get("E2_SMAXX", "0"))           # highest centre in units of R (0 = the default rule, 0.3 x highest zero)
SKIP_O = os.environ.get("E2_SKIP_O", "0") != "0"         # 1 = no members at the n that are not prime powers
def centres(dphi):
    s = XLOW * R; res = []
    d0 = dphi / (0.5 * math.log(2.0))
    smax = SMAXX * R if SMAXX else 0.3 * (XSOLVE * R if XSOLVE else gam[-1])
    while s < smax:
        xx = s / R
        if xx <= 1.0:
            step = d0
        else:
            rate = 0.5 * math.log(2 * xx / (xx + math.sqrt(xx * xx - 1)))
            step = max(d0, min(dphi / rate, 0.35 * s))
        res.append((s, 0.75 * step)); s += step
    return np.array([r[0] for r in res]), np.array([r[1] for r in res])
def mangoldt(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0
sM, aM = centres(DPM); sS, aS = centres(DPS)
blocks = [("M", 1, "c", sM, aM)]
for n in range(2, c):
    kind = "P" if mangoldt(n) > 0 else "O"
    if kind == "O" and SKIP_O:
        continue
    blocks.append((kind, n, "c", sS, aS))
    if c % n != 0:
        blocks.append((kind, n, "a", sS, aS))
def newvals(t, n, kind, s, a):
    """values Re B(1/2 + it) of the 2 len(s) real members of one block (cos-type first, then sin-type), scaled to size 1"""
    w = 0.5 + 1j * t[:, None]
    E1 = np.exp(w * (Lf / 2 - math.log(n)))
    if kind == "c":
        al = (a - 1j * s)[None, :]; alc = (a + 1j * s)[None, :]
        E2 = np.exp(-w * Lf / 2); ln_ = math.log(n / c)
        Ta = (E1 - E2 * np.exp(al * ln_)) / (al + w)
        Tb = (E1 - E2 * np.exp(alc * ln_)) / (alc + w)
    else:
        al = (a + 1j * s)[None, :]; alc = (a - 1j * s)[None, :]
        E3 = np.exp(w * Lf / 2); ln_ = math.log(n)
        Ta = (E3 * np.exp(-al * ln_) - E1) / (w - al)
        Tb = (E3 * np.exp(-alc * ln_) - E1) / (w - alc)
    sc = (a + 0.5)[None, :] * math.sqrt(n) / c ** 0.25
    return np.concatenate([((Ta + Tb) / 2).real * sc, ((Ta - Tb) / 2j).real * sc], axis=1)
order1 = ["M", "P", "O"]
blocks = sorted(blocks, key=lambda b: order1.index(b[0]))            # main, then prime powers, then the other n
bstart = np.cumsum([0] + [2 * len(b[3]) for b in blocks])            # first column of each block among the new columns
nNew = int(bstart[-1]); nS = nm - 1; M_ = nS + nNew                  # column M_ is the target (the even guess)
def cols_of(kinds):
    return np.array([k for i, b in enumerate(blocks) if b[0] in kinds for k in range(bstart[i], bstart[i + 1])], dtype=int)
pr("centres per point: main %d (from %.2f R to %.1f R), side %d; widths from %.2f to %.0f" % (len(sM), sM[0] / R, sM[-1] / R, len(sS), aM.min(), aM.max()))
pr("new members: main (n = 1) %d, prime powers %d, other n %d   [zeros used: %d]" % (len(cols_of("M")), len(cols_of("P")), len(cols_of("O")), nz))
# fourth task: a guard on the memory.  Rule read from the earlier runs: about 220 + 45 (columns/1000)^2 MB (more with E2_XSOLVE).
MEMLIM = float(os.environ.get("E2_MEMLIMIT_MB", "0"))
if MEMLIM:
    est_ = 220 + 45 * ((M_ + 1) / 1000.0) ** 2 * (1.35 if XSOLVE else 1.0)
    pr("memory expected from the number of columns (%d): about %.0f MB; limit set for this run: %.0f MB" % (M_, est_, MEMLIM))
    if est_ > MEMLIM:
        pr("STOPPED before the energy matrix is built: too many columns for the memory limit")
        out.close(); sys.exit(3)
above = x > 1
g0 = 1.0 / math.sqrt(np.mean(RZ[above, 0] ** 2))            # overall scale: the guess has size 1 above the edge
ysm = RZ[:, 0] * g0
Csm = (RZ[:, 1:] - bb[1:][None, :] * RZ[:, [0]]) * g0        # smooth columns with zero value at t = 0
# value at t = 0 of the new members, in units of the value of the guess (tiny: about e^(-2 pi c))
nu_all = np.concatenate([newvals(np.array([0.0]), b[1], b[2], b[3], b[4])[0] for b in blocks]) / g0
def tall(rows):
    """the least-squares matrix [smooth columns | new columns | target] for the given rows (weights of the tail included).
    Every column has the value zero at t = 0 (the new members: minus nu times the guess), so F(0) stays fixed exactly."""
    t = gam[rows]
    A = np.empty((len(rows), M_ + 1), order="F")
    A[:, :nS] = Csm[rows]
    for i, b in enumerate(blocks):
        A[:, nS + bstart[i]:nS + bstart[i + 1]] = newvals(t, b[1], b[2], b[3], b[4])
    yr = ysm[rows]; wr = wrow[rows]
    for k in range(nS, M_):
        A[:, k] -= nu_all[k - nS] * yr
    A[:, M_] = yr
    for k in range(M_ + 1):
        A[:, k] *= wr
    return A
def rho_of(res2):
    """res2 = sum of squares of the weighted residual in the scaled units"""
    return F0 ** 2 * 2 * res2 / g0 ** 2 / d4
CLAIM = {}
def solve_family(cols, mu):
    """smallest energy over the smooth members and the new members 'cols', with the penalty mu^2 x (sum of squares of the
    weights of the new members).  Returns the smooth weights, the new weights (full length) and rho (the true energy of
    the state with these weights: the penalty is not in it)."""
    idx = np.concatenate([np.arange(nS), nS + cols]).astype(int)
    G = KS[np.ix_(idx, idx)]                      # a copy; it is symmetric, so its transpose view is Fortran-ordered
    G[np.arange(nS, len(idx)), np.arange(nS, len(idx))] += mu * mu
    _, a, info = dposv(G.T, -KS[idx, M_], lower=0, overwrite_a=1, overwrite_b=0)
    assert info == 0, "the energy matrix is not positive definite (info %d)" % info
    del G
    Ka = np.concatenate([K[idx[i0:i0 + 400]][:, idx] @ a for i0 in range(0, len(idx), 400)])
    e = float(a @ Ka + 2 * a @ K[idx, M_] + K[M_, M_])
    if XSOLVE:
        Ka2 = np.concatenate([KS[idx[i0:i0 + 400]][:, idx] @ a for i0 in range(0, len(idx), 400)])
        CLAIM[(len(cols), mu)] = rho_of(float(a @ Ka2 + 2 * a @ KS[idx, M_] + KS[M_, M_])) * norm_factor(a[:nS])
    beta = np.zeros(nNew); beta[cols] = a[nS:]
    return a[:nS], beta, rho_of(e) * norm_factor(a[:nS])
# ring-point tools --------------------------------------------------------------------------------------------------
def ring_ratio(j, a_s, beta, bl):
    """(state / even guess) at the ring point j, both with F(0) = 1"""
    r = 1.0 + sum(a_s[k - 1] * (float((BR[j][k] / BR[j][0]).mid()) - bb[k]) for k in range(1, nm))
    if beta is not None and np.any(beta):
        t = np.array([2 * math.pi * j / Lf])
        v = np.concatenate([newvals(t, b[1], b[2], b[3], b[4]) for b in bl], axis=1)[0]
        r += float(v @ beta) / (g0 * float(BR[j][0].mid())) - float(nu_all @ beta)
    return r
def jx(xx):
    return max(1, int(round(xx * R * Lf / (2 * math.pi))))
def shapes(j):
    xr = 2 * math.pi * j / Lf / R; pp = math.asin(xr)
    return xr, -math.log(math.cos(pp / 2)), -0.25 * math.log(math.cos(pp))
def true_ratio(j):
    return float(((-1) ** j * xi[j] / xi[0] / (BR[j][0])).mid())
def delta01(a_s, beta, bl):
    j = jx(0.1); xr, s1, s2 = shapes(j)
    return math.log(ring_ratio(j, a_s, beta, bl)) / s1
# unit-norm form (Luekens): norm of psi_8 (edge-normalised) / norm of psi_4 over the ring modes below 1.3 R
k8 = mem.index(8)
n4 = mp.mpf(1) + 2 * mp.fsum(tomp(BR[j][0]) ** 2 for j in jring)
n8 = mp.mpf(float(bb[k8])) ** 2 + 2 * mp.fsum(tomp(BR[j][k8]) ** 2 for j in jring)
unit8 = float(mp.sqrt(n8 / n4))
# EXACT norm (new in this script).  For a function on the window, norm^2 = (1/L) (F(0)^2 + 2 sum over the ring points F(t_j)^2).
# So a state with unit norm has F(0)^2 = L / (1 + 2 sum_j (F(t_j)/F(0))^2).  edge_family.py used the rule of T9.4 instead
# (an expansion in 1/c).  Here the sum is done for the even guess (n4) and again for every family state.
F0 = math.sqrt(Lf / float(n4))
rj = np.array([float(BR[j][0].mid()) for j in jring])
rjk = np.array([[float((BR[j][k] / BR[j][0]).mid()) for k in range(nm)] for j in jring])
def norm_factor(a_s):
    """(norm^2 of the even guess) / (norm^2 of the family state), both with F(0) = 1  (new members: negligible)"""
    ratio = 1.0 + (rjk[:, 1:] - bb[1:][None, :]) @ a_s
    return float(n4) / (1.0 + 2 * float(np.sum((ratio * rj) ** 2)))
pr("norm: F(0)^2 of the even guess with unit norm, exact sum over the ring points: %.6f;  rule of T9.4 used by edge_family.py: %.6f  (ratio %.5f)" % (
    F0 ** 2, F0_rule ** 2, F0 ** 2 / F0_rule ** 2))
def a8c2(a_s):
    a0 = 1.0 - float(np.sum(a_s * bb[1:]))
    return a_s[k8 - 1] / a0 * unit8 * c ** 2
# ---------------------------------------------------------------------------------------------------------------------
# 4. the minimisation
# ---------------------------------------------------------------------------------------------------------------------
res = {"c": c, "N_true": Ntrue, "rho_true": rho_true, "dphi_main": DPM, "dphi_side": DPS, "xlow": XLOW, "families": []}
pr("")
pr("ENERGIES (rho = eps/delta_4).  True state at N = %d: rho = %.4f.   Values of edge_family.py (with the rule of T9.4 for the norm): even guess %.4f, smooth family (%d members) %.4f" % (
    Ntrue, rho_true, rho_even_old, Jmax, rho_AQ7_old))
t0 = time.time()
K = np.zeros((M_ + 1, M_ + 1), order="F")
K2 = np.zeros((M_ + 1, M_ + 1), order="F") if XSOLVE else None
for i0 in range(0, nz, 1000):
    A_ = tall(np.arange(i0, min(nz, i0 + 1000)))
    K = dsyrk(1.0, A_, beta=1.0, c=K, trans=1, lower=0, overwrite_c=1)       # upper triangle of K += A^T A, in place
    if XSOLVE and x[i0] <= XSOLVE:
        rr_ = np.arange(i0, min(nz, i0 + 1000))
        A_ *= (wrow2[rr_] / wrow[rr_])[:, None]
        K2 = dsyrk(1.0, A_, beta=1.0, c=K2, trans=1, lower=0, overwrite_c=1)
    del A_
for Kx in ([K, K2] if XSOLVE else [K]):
    for j0 in range(0, M_ + 1, 512):                                          # copy the upper triangle to the lower one
        j1 = min(M_ + 1, j0 + 512)
        blk = Kx[j0:j1, j0:].copy()
        dd = np.triu(blk[:, :j1 - j0]); dd = dd + dd.T - np.diag(np.diag(dd))
        Kx[j1:, j0:j1] = blk[:, j1 - j0:].T
        Kx[j0:j1, j0:j1] = dd
KS = K2 if XSOLVE else K                                                      # the matrix that the minimisation sees
pr("energy matrix (%d zeros, %d columns) in %.1f s" % (nz, M_, time.time() - t0))
nO = len(cols_of("O"))
fam_defs = [("even guess", None), ("S", cols_of("")), ("S+M", cols_of("M")), ("S+M+P", cols_of("MP"))]
if nO:
    fam_defs.append(("S+M+P+O", cols_of("MPO")))
fam_defs.append(("S+P", cols_of("P")))
if nO:
    fam_defs.append(("S+P+O", cols_of("PO")))
MUS = [float(v) for v in os.environ.get("E2_MU", "0.3,0.1,0.03,0.01,0.003").split(",")]
MU_REF = float(os.environ.get("E2_MU_REF", "0.03"))
pr("  Penalty: mu^2 x (sum of squares of the weights of the new members), in units where the edge wave of the guess and the peak of")
pr("  every new member have size 1.  It keeps the new part of 'edge size' (weights of order 1 to 1000), which is what makes the")
pr("  norm rule F(0) = fixed valid.  The energy shown is the true energy of the state found (the penalty is not in it).")
pr("  1/g0 = size of the edge wave of the guess / its value at t = 0 = %.2e" % (1 / g0))
pr("   family       members    mu       rho        rho/true   kappa_eff   weight of psi_8   delta(x=0.1)   a_8 c^2     largest / rms new weight   largest smooth weight")
sol = {}
for name, cols in fam_defs:
    if cols is None:
        pr("   %-10s   %5d    %-6g  %8.4f    %.4f     %.3f" % (name, 0, 0, rho_of(K[M_, M_]), rho_of(K[M_, M_]) / rho_true, rho_of(K[M_, M_]) / 3.3171))
        sol[name] = (np.zeros(nS), np.zeros(nNew), blocks, rho_of(K[M_, M_]))
        continue
    for mu in (MUS if len(cols) else [MU_REF]):
        a_s, beta, rho = solve_family(cols, mu)
        a0 = 1.0 - float(np.sum(a_s * bb[1:]))
        dl = delta01(a_s, beta, blocks)
        bsel = beta[cols]
        pr("   %-10s   %5d    %-6g  %8.4f    %.4f     %.3f       %+.4f          %.4f        %.5f      %.1e  %.1e    %.2f" % (
            name, nS + len(cols), mu if len(cols) else 0, rho, rho / rho_true, rho / 3.3171, a_s[k8 - 1] / a0, dl, -a8c2(a_s), np.max(np.abs(bsel)) if len(cols) else 0.0,
            np.sqrt(np.mean(bsel ** 2)) if len(cols) else 0.0, np.max(np.abs(a_s))))
        res["families"].append({"name": name, "members": int(nS + len(cols)), "mu": mu if len(cols) else 0, "rho": rho, "rho_over_true": rho / rho_true, "w8": float(a_s[k8 - 1] / a0),
                                "delta01": dl, "a8c2": float(-a8c2(a_s)), "max_new_weight": float(np.max(np.abs(bsel))) if len(cols) else 0.0})
        if XSOLVE:
            res["families"][-1]["rho_seen_by_minimiser"] = CLAIM[(len(cols), mu)]
            pr("                 held-out test: value with the zeros below %.0f R only (what the minimiser saw) %.4f;  with all zeros %.4f;  difference %+.2f%%" % (
                XSOLVE, CLAIM[(len(cols), mu)], rho, 100 * (rho / CLAIM[(len(cols), mu)] - 1)))
        if mu == MU_REF:
            sol[name] = (a_s, beta, blocks, rho)
del K
if XSOLVE:
    del K2
    json.dump(res, open(D + "edge2_family_c%d%s.json" % (c, TAG), "w"), indent=1)
    import resource as _r
    pr("total time %.1f s; largest memory use of this process %.0f MB   (held-out test: the other tables are not made)" % (time.time() - t_start, _r.getrusage(_r.RUSAGE_SELF).ru_maxrss / 1e6))
    out.close(); sys.exit(0)
pr("   The tables below are for mu = %g." % MU_REF)
final = "S+M+P+O" if nO else "S+M+P"
pr("   (true state: delta(x=0.1) = %.4f)" % (math.log(true_ratio(jx(0.1))) / shapes(jx(0.1))[1]))
# stored states at other matrix sizes (only their eigenvalue and one ring coefficient are read): the dependence on N
extra_states = [p_ for p_ in os.environ.get("E2_STATES", "").split(",") if p_]
if extra_states:
    pr("")
    pr("  STORED STATES at other matrix sizes N, against the family (which has no matrix size):")
    pr("       N     ring top / R      rho       delta(x=0.1)")
    jj = jx(0.1); s1_ = shapes(jj)[1]; ntab = []
    for p_ in extra_states + [path]:
        dd = json.load(open(p_)); xs = dd.get("xi", dd.get("xi_unit")); ev = arb(dd.get("smallest_eigenvalue", dd.get("eps")))
        Nn = len(xs) - 1
        rr = float(((-1) ** jj * arb(xs[jj]) / arb(xs[0]) / BR[jj][0]).mid())
        rho_n = float(ev.mid()) / d4 if d4 > 1e-290 else float("nan")
        pr("   %6d     %6.1f        %8.4f      %.4f" % (Nn, 2 * math.pi * Nn / Lf / R, rho_n, math.log(rr) / s1_))
        ntab.append([Nn, rho_n, math.log(rr) / s1_])
    pr("   family %-10s           %8.4f      %.4f      (mu = %g)" % (final, sol[final][3], delta01(sol[final][0], sol[final][1], blocks), MU_REF))
    res["N_trend"] = ntab
# ---------------------------------------------------------------------------------------------------------------------
# 5. below the edge: the extra factor and its shape
# ---------------------------------------------------------------------------------------------------------------------
pr("")
pr("BELOW THE EDGE: D = ln(state / even guess) at ring points, divided by s1 = -ln cos(p/2) and by s2 = -(1/4) ln cos p")
shown = [nme for nme in ("S", "S+M", "S+M+P", "S+M+P+O", "S+P+O") if nme in sol]
pr("     x        s1        s2      | true: D/s1   D/s2  | " + " | ".join("%-9s D/s1   D/s2 " % nme for nme in shown))
rows_below = []
jdone = set()
for xx in (0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9):
    j = jx(xx)
    if j not in BR or j in jdone:
        continue
    jdone.add(j)
    xr, s1, s2 = shapes(j)
    tr = true_ratio(j); Dt = math.log(tr) if tr > 0 else float("nan")
    line = "  %6.3f   %.5f   %.5f  |    %7.4f  %7.4f  | " % (xr, s1, s2, Dt / s1, Dt / s2)
    row = {"x": xr, "s1": s1, "s2": s2, "true": Dt}
    for nme in shown:
        a_s, beta, bl, _ = sol[nme]
        rr = ring_ratio(j, a_s, beta, bl); Dm = math.log(rr) if rr > 0 else float("nan")
        line += "          %7.4f %7.4f | " % (Dm / s1, Dm / s2); row[nme] = Dm
    pr(line); rows_below.append(row)
res["below"] = rows_below
def flat(key, sh):
    v = np.array([r[key] / r[sh] for r in rows_below if 0.09 < r["x"] < 0.61 and np.isfinite(r[key])])
    return (v.max() - v.min()) / np.mean(v)
pr("  drift of D/shape from x = 0.1 to 0.6 (max - min over mean):  true: s1 %.3f, s2 %.3f;  " % (flat("true", "s1"), flat("true", "s2")) + ";  ".join(
    "%s: s1 %.3f, s2 %.3f" % (nme, flat(nme, "s1"), flat(nme, "s2")) for nme in shown))
res["drift"] = {"true": [flat("true", "s1"), flat("true", "s2")], **{nme: [flat(nme, "s1"), flat(nme, "s2")] for nme in shown}}
# the same thing as a power series in v = -tan^2(p/2):  D = -(c_1 (v + v^3/3) + c_2 v^2).  Shape s1 = cos(p/2)^(-delta) has
# c_k = delta/(2k) for all k (c_2/c_1 = 1/2);  shape s2 = (cos p)^(-delta/4) has c_k = delta/(2k) for odd k only (c_2/c_1 = 0).
jfit = [j for j in jring if 0.04 < 2 * math.pi * j / Lf / R < 0.62]
vv = np.array([-math.tan(math.asin(2 * math.pi * j / Lf / R) / 2) ** 2 for j in jfit])
def vfit(Dv):
    ok = np.isfinite(Dv)
    A_ = np.array([-vv[ok] - vv[ok] ** 3 / 3, -vv[ok] ** 2]).T
    cf = np.linalg.lstsq(A_, Dv[ok], rcond=None)[0]
    return cf, float(np.max(np.abs(A_ @ cf - Dv[ok])))
pr("")
pr("  THE SHAPE as a power series in v = -tan^2(p/2), fitted on the %d ring points with 0.04 < x < 0.62:  D = -(c_1 (v + v^3/3) + c_2 v^2)" % len(jfit))
pr("  [cos(p/2)^(-delta) has c_2/c_1 = 0.5;   (cos p)^(-delta/4) has c_2/c_1 = 0;  both have the third coefficient c_1/3]")
pr("     state        2 c_1 (= delta)    c_2/c_1     largest error of the fit / largest D")
vres = {}
def lnpos(r_):
    return math.log(r_) if r_ > 0 else float("nan")
for nme in ["true"] + shown:
    if nme == "true":
        Dv = np.array([lnpos(true_ratio(j)) for j in jfit])
    else:
        a_s, beta, bl, _ = sol[nme]
        Dv = np.array([lnpos(ring_ratio(j, a_s, beta, bl)) for j in jfit])
    cf, err = vfit(Dv)
    pr("     %-10s     %.4f           %+.3f      %.1e" % (nme, 2 * cf[0], cf[1] / cf[0], err / np.nanmax(np.abs(Dv))))
    vres[nme] = [float(2 * cf[0]), float(cf[1] / cf[0]), float(err / np.nanmax(np.abs(Dv)))]
if extra_states:
    pr("")
    pr("  THE SHAPE of the stored states at other matrix sizes (same ring points, same fit):")
    pr("       N     ring top / R    delta(x=0.1)   drift of D/s1   drift of D/s2   (x = 0.1 to 0.6)    2 c_1     c_2/c_1")
    jsh = sorted(set(jx(xx) for xx in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6)))
    shtab = []
    for p_ in extra_states + [path]:
        dd = json.load(open(p_)); xs = dd.get("xi", dd.get("xi_unit")); Nn = len(xs) - 1
        def rat(j):
            return float(((-1) ** j * arb(xs[j]) / arb(xs[0]) / BR[j][0]).mid()) if j < len(xs) else float("nan")
        d1 = np.array([lnpos(rat(j)) / shapes(j)[1] for j in jsh]); d2 = np.array([lnpos(rat(j)) / shapes(j)[2] for j in jsh])
        cf, err = vfit(np.array([lnpos(rat(j)) for j in jfit]))
        f1 = (d1.max() - d1.min()) / d1.mean(); f2 = (d2.max() - d2.min()) / d2.mean()
        pr("   %6d     %6.1f         %.4f         %.3f           %.3f                            %.4f    %+.3f" % (Nn, 2 * math.pi * Nn / Lf / R, d1[0], f1, f2, 2 * cf[0], cf[1] / cf[0]))
        shtab.append([Nn, float(d1[0]), float(f1), float(f2), float(2 * cf[0]), float(cf[1] / cf[0])])
    a_s, beta, bl, _ = sol[final]
    d1 = np.array([lnpos(ring_ratio(j, a_s, beta, bl)) / shapes(j)[1] for j in jsh]); d2 = np.array([lnpos(ring_ratio(j, a_s, beta, bl)) / shapes(j)[2] for j in jsh])
    pr("   family %-10s        %.4f         %.3f           %.3f                            %.4f    %+.3f" % (final, d1[0], (d1.max() - d1.min()) / d1.mean(), (d2.max() - d2.min()) / d2.mean(), vres[final][0], vres[final][1]))
    res["N_shape"] = shtab
res["vfit"] = vres
# ---------------------------------------------------------------------------------------------------------------------
# 6. at the zeros: the states of the families, direct check of the energy, bands
# ---------------------------------------------------------------------------------------------------------------------
def state_at(t, smooth_vals, a_s, beta, bl):
    """F(t)/F(0) of the family state; smooth_vals = values of the smooth members (divided by b_1) at t"""
    f = smooth_vals[:, 0] + (smooth_vals[:, 1:] - bb[1:][None, :] * smooth_vals[:, [0]]) @ a_s
    if np.any(beta):
        acc = np.zeros(len(t))
        for i0 in range(0, len(t), 4000):
            tt = t[i0:i0 + 4000]; k0 = 0
            for b in bl:
                nb = 2 * len(b[3])
                bt = beta[k0:k0 + nb]
                if np.any(bt):
                    acc[i0:i0 + 4000] += newvals(tt, b[1], b[2], b[3], b[4]) @ bt
                k0 += nb
        f = f + acc / g0
    return f
pr("")
pr("AT THE ZETA ZEROS: 2 sum F(gamma)^2 by bands of x, divided by delta_4 (direct evaluation of the states)")
names_z = ["even guess"] + shown
Fz = {nme: F0 * math.sqrt(norm_factor(sol[nme][0])) * state_at(gam, RZ, *sol[nme][:3]) for nme in names_z}
hasT = np.isfinite(FTn)
bands = [(0.0, 0.5), (0.5, 0.9), (0.9, 1.0), (1.0, 1.1), (1.1, 1.3), (1.3, 1.6), (1.6, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 14.0), (14.0, 30.0), (30.0, 120.0)]
pr("     band of x     zeros   true        " + "   ".join("%-10s" % nme for nme in names_z))
band_rows = []
for (lo, hi) in bands:
    m = (x >= lo) & (x < hi)
    if m.sum() == 0:
        continue
    line = "   %6.2f-%6.2f   %5d   " % (lo, hi, m.sum()); row = {"lo": lo, "hi": hi, "n": int(m.sum())}
    if hasT[m].all():
        e = 2 * np.sum(FTn[m] ** 2) / d4; line += "%9.4f   " % e; row["true"] = float(e)
    else:
        line += "    -       "
    for nme in names_z:
        e = 2 * np.sum(Fz[nme][m] ** 2) / d4; line += "%9.4f    " % e; row[nme] = float(e)
    pr(line); band_rows.append(row)
line = "   all zeros + tail          " + "            "
for nme in names_z:
    e = 2 * np.sum((wrow * Fz[nme]) ** 2) / d4
    line += "%9.4f    " % e
pr(line + "  (must agree with the table of energies)")
res["bands"] = band_rows
if hasT.any():
    m = (x > 1.05) & hasT
    pr("  zero by zero above 1.05 R (%d zeros): correlation with the true F(gamma), and sum (true - model)^2 / sum true^2:" % m.sum())
    for nme in names_z:
        fm = Fz[nme][m]; ft = FTn[m]
        corr = np.sum(fm * ft) / math.sqrt(np.sum(fm ** 2) * np.sum(ft ** 2)); resid = np.sum((ft - fm) ** 2) / np.sum(ft ** 2)
        pr("     %-10s  %.4f   %.4f" % (nme, corr, resid)); res.setdefault("zero_by_zero", {})[nme] = [float(corr), float(resid)]
# ---------------------------------------------------------------------------------------------------------------------
# 7. the fine grid above the edge: side waves, main wave, positions of the zeros of F
# ---------------------------------------------------------------------------------------------------------------------
lvf = D + "edge_levels_c%d.npz" % c
if os.path.exists(lvf) and (Gm_own is None or len(Gm_own)):
    Y = np.load(lvf); ts = Y["t"]; FTg = Y["Ftrue"]; ml = [int(v) for v in Y["mem"]]
    Gm = Gm_own if Gm_own is not None else Y["members"][:, [ml.index(m_) for m_ in mem]]
    xg = ts / R; hh = ts[1] - ts[0]
    Fg = {nme: state_at(ts, Gm, *sol[nme][:3]) for nme in names_z}
    Fg["true"] = FTg
    def theta_rs(t):
        return t / 2 * np.log(t / (2 * math.pi * math.e)) - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)
    def phase_fun(kappa, tmax):
        ttp = 1 + math.sqrt(1 - kappa / gf)
        def U(tau_): return (tau_ + kappa / (gf * tau_)) / 2
        ta = ttp + (np.linspace(0, 1, 400001) ** 2) * (tmax / gf - ttp + 1e-9)
        qa = np.arccosh(np.maximum(U(ta), 1.0))
        za = (gf / 2) * cumulative_trapezoid(qa, ta, initial=0.0)
        return lambda t: np.interp(np.asarray(t) / gf, ta, za) + math.pi / 4
    Phi = phase_fun(9.0, ts[-1] * 1.01)
    phi0 = theta_rs(ts) - Phi(ts)
    band_sets = {5: [(4, 10), (10, 25), (25, 60)], 8: [(4, 10), (10, 20), (20, 40)], 13: [(3, 6), (6, 12), (12, 20)], 20: [(3, 5), (5, 8), (8, 12)], 30: [(2.5, 4), (4, 6.3)]}
    classes = [n for n in range(1, c) if not (c % n == 0 and n * n > c)]
    pr("")
    pr("SIDE WAVES far above the edge (same fit as edge_sidewaves.py): size of the wave with the phase of lambda/n, relative to the main wave.")
    pr("  'law' = Lambda(n)/(sqrt(n) ln(t/2 pi)) (Botha's kink weight, first order).  A star marks a prime power; 'n&m' = two n with the same frequency.")
    snames = ["even guess"] + [nme for nme in ("S", final) if nme in Fg] + ["true"]
    side_res = {}
    for (lo, hi) in band_sets.get(c, []):
        m = (xg >= lo) & (xg < hi)
        if m.sum() < 200:
            continue
        tt = ts[m]; env = tt * (1 - 1 / xg[m] ** 2) ** 0.25
        cols_ = []
        for n in classes:
            ps = phi0[m] - tt * math.log(n)
            cols_.append(np.cos(ps)); cols_.append(np.sin(ps))
        A = np.array(cols_).T
        amps = {}
        for nme in snames:
            y_ = Fg[nme][m] * env
            coef, *_ = np.linalg.lstsq(A, y_, rcond=None)
            amps[nme] = (np.sqrt(coef[0::2] ** 2 + coef[1::2] ** 2), 1 - np.sum((y_ - A @ coef) ** 2) / np.sum(y_ ** 2))
        om = math.log(math.sqrt(lo * hi) * R / (2 * math.pi))
        pr("  band x = %g to %g (ln(t/2 pi) = %.2f); share of the signal explained by the fit: " % (lo, hi, om) + ", ".join("%s %.3f" % (nme, amps[nme][1]) for nme in snames))
        pr("     n         " + "   ".join("%-10s" % nme for nme in snames) + "   law")
        rows = []
        for k, n in enumerate(classes):
            if n == 1:
                continue
            pair = (c % n == 0 and n * n < c)
            lab = ("%d&%d" % (n, c // n)) if pair else "%d" % n
            vals = [amps[nme][0][k] / amps[nme][0][0] for nme in snames]
            law = mangoldt(n) / (math.sqrt(n) * om)
            pr("   %6s%s    " % (lab, "*" if mangoldt(n) > 0 else " ") + "   ".join("%-10.3f" % v for v in vals) + "   %.3f" % law)
            rows.append({"n": n, "pair": bool(pair), "prime_power": bool(mangoldt(n) > 0), "law": law, **{nme: float(v) for nme, v in zip(snames, vals)}})
        mw = {nme: float((amps[nme][0][0] / amps["even guess"][0][0]) ** 2) for nme in snames}
        pr("     main wave, (size / size of the even guess)^2:  " + ",  ".join("%s %.3f" % (nme, mw[nme]) for nme in snames[1:]))
        side_res["%g-%g" % (lo, hi)] = {"rows": rows, "main2": mw, "omega": om}
    res["side"] = side_res
    # positions of the zeros of F
    def zeros_of(f):
        sg = np.sign(f); k = np.nonzero(sg[:-1] * sg[1:] < 0)[0]
        return ts[k] - f[k] * hh / (f[k + 1] - f[k])
    def pairdiff(za_, zb_):
        k = np.clip(np.searchsorted(zb_, za_), 1, len(zb_) - 1)
        near = np.where(np.abs(zb_[k] - za_) < np.abs(zb_[k - 1] - za_), zb_[k], zb_[k - 1])
        return (za_ - near) * Lf / (2 * math.pi)
    def ms(v):
        v = v[np.abs(v) < 0.5]
        return "      -       " if len(v) < 3 else "%+.3f+-%.3f" % (np.mean(v), np.std(v) / math.sqrt(len(v)))
    zz = {nme: zeros_of(Fg[nme]) for nme in Fg}
    lbands = [(1.15, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 14.0), (14.0, 30.0), (30.0, 60.0)]
    lnames = [nme for nme in ("S", "S+M", final) if nme in Fg]
    lnames = [nme for i, nme in enumerate(lnames) if nme not in lnames[:i]]
    pr("")
    pr("POSITIONS OF THE ZEROS OF F above the edge, in ring spacings: mean +- error of the mean")
    pr("   band of x    levels   true - even guess   " + "   ".join("%-18s" % (nme + " - even guess") for nme in lnames) + "   " + "   ".join("%-18s" % ("true - " + nme) for nme in lnames) + "   wave size^2: true/guess  " + "  ".join("%s/guess" % nme for nme in lnames))
    lev_rows = []
    for (lo, hi) in lbands:
        mt = (zz["true"] >= lo * R) & (zz["true"] < hi * R)
        if mt.sum() < 5:
            continue
        row = {"lo": lo, "hi": hi, "n": int(mt.sum())}
        line = "  %6.2f-%6.2f  %5d   %s      " % (lo, hi, mt.sum(), ms(pairdiff(zz["true"][mt], zz["even guess"])))
        dv = pairdiff(zz["true"][mt], zz["even guess"]); row["true-guess"] = float(np.mean(dv[np.abs(dv) < 0.5]))
        for nme in lnames:
            mm = (zz[nme] >= lo * R) & (zz[nme] < hi * R)
            dv = pairdiff(zz[nme][mm], zz["even guess"]); line += ms(dv) + "       "
            row[nme + "-guess"] = float(np.mean(dv[np.abs(dv) < 0.5])) if (np.abs(dv) < 0.5).sum() else None
        for nme in lnames:
            dv = pairdiff(zz["true"][mt], zz[nme]); line += ms(dv) + "       "
            row["true-" + nme] = float(np.mean(dv[np.abs(dv) < 0.5])) if (np.abs(dv) < 0.5).sum() else None
        mg = (xg >= lo) & (xg < hi)
        sg = np.sum(Fg["even guess"][mg] ** 2)
        line += "   %.3f   " % (np.sum(FTg[mg] ** 2) / sg) + "  ".join("%.3f" % (np.sum(Fg[nme][mg] ** 2) / sg) for nme in lnames)
        row["size_true"] = float(np.sum(FTg[mg] ** 2) / sg)
        for nme in lnames:
            row["size_" + nme] = float(np.sum(Fg[nme][mg] ** 2) / sg)
        pr(line); lev_rows.append(row)
    res["levels"] = lev_rows
json.dump(res, open(D + "edge2_family_c%d%s.json" % (c, TAG), "w"), indent=1)
np.savez(D + "edge2_family_c%d%s.npz" % (c, TAG), **{("w_" + nme.replace("+", "")): np.concatenate([sol[nme][0], sol[nme][1]]) for nme in sol})
import resource
pr("total time %.1f s; largest memory use of this process %.0f MB" % (time.time() - t_start, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
out.close()
