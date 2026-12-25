"""Edge task 2, fourth task (25 December 2026): the family state against the stored matrix states, coefficient by coefficient.

The coefficient xi_j of a matrix state is its transform at ring point j:  xi_j / xi_0 = (-1)^j F(t_j) / F(0),  t_j = 2 pi j / ln c.
The family state of edge2_family.py is a function on the window, so it has such a number for EVERY j (it has no matrix).
This script takes the weights stored by a run of edge2_family.py (edge2_family_c{c}{tag}.npz), builds the family state
again with the same formulas (copied from edge2_family.py), and compares it with stored matrix states:
  1. below the edge: the extra factor D = ln(state / even guess), delta = D / (-ln cos(p/2)) at x = 0.1, the shape numbers;
  2. above the edge: the coefficients, block by block (size, and how well the family follows the matrix state);
  3. the places where the running mean of j^2 xi_j changes sign (the "places with no weight", FINDINGS F32.16 and F32.20).
     The functions lead, m, place and crossings are copied unchanged from experiments/exp32h_sign_places.py (the coordinator's).
Nothing is fitted.  No eigenvalue run: only stored states and stored weights are read.

Usage:  edge2_coeffs.py c Jmax jtop state1.json [state2.json ...]
        (Jmax = number of smooth members of the family run; jtop = highest ring point at which the family is evaluated)
Environment: E2_TAG (tag of the family run, default none = the reference run), E2_DPHI_MAIN, E2_DPHI_SIDE, E2_XLOW, E2_SMAXX as in that run.
Output: edge2_coeffs_c{c}{tag}.txt, .json.     Memory: about 200 MB.  Time: below one minute.
"""
import glob, json, math, os, sys, time
import numpy as np
import mpmath as mp
sys.path.insert(0, "results/exp25_theory")
from flint import acb, arb, acb_mat, arb_mat
import pm

D = "results/exp25_theory/"
c = int(sys.argv[1]); Jmax = int(sys.argv[2]); JTOP = int(sys.argv[3]); paths = sys.argv[4:]
DPM = float(os.environ.get("E2_DPHI_MAIN", "0.5")); DPS = float(os.environ.get("E2_DPHI_SIDE", "1.0"))
XLOW = float(os.environ.get("E2_XLOW", "0.85")); TAG = os.environ.get("E2_TAG", "")
SMAXX = float(os.environ.get("E2_SMAXX", "0"))           # highest centre in units of R, as in the family run (0 = its default rule)
out = open(D + "edge2_coeffs_c%d%s.txt" % (c, TAG), "w")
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
# 1. the smooth members (copied from edge2_family.py, section 1)
# ---------------------------------------------------------------------------------------------------------------------
S = pm.setup(c, ns=tuple(ns), extra=max(150, int(0.72 * 2 * math.pi * c) + 15))
g = S["gamma"]; g2 = g * g; gf = float(g.mid()); R = 4 * math.pi * c
lam = arb(c).sqrt(); L = arb(c).log(); Lf = math.log(c)
J = S["J"] + 40
r2 = [(arb(n) / c) ** 2 for n in range(1, c)]
cols = []
for n in ns:
    chi = S[n]["chi"]
    p = [arb(1)]; prev = arb(0)
    for m_ in range(J - 1):
        nxt = mid(((arb(2 * m_ * (2 * m_ + 1)) - chi) * p[m_] + g2 * prev) / arb((2 * m_ + 2) * (2 * m_ + 1)))
        prev = p[m_]; p.append(nxt)
    tot = arb(0)
    for x_ in p:
        tot += x_
    p = [mid(x_ / tot) for x_ in p]
    pw = [arb(1)] * (c - 1); q = []
    for m_ in range(J):
        s_ = arb(0)
        for x_ in pw:
            s_ += x_
        q.append(mid(p[m_] * s_))
        pw = [mid(x_ * y_) for x_, y_ in zip(pw, r2)]
    M1 = arb(0)
    for m_ in range(J):
        M1 += p[m_] / (2 * m_ + 1)
    S[n]["M1"] = mid(M1)
    cols.append(p); cols.append(q)
PM = arb_mat(J, 2 * len(ns), [cols[k][m_] for m_ in range(J) for k in range(2 * len(ns))])
lnn = [arb(n).log() for n in range(1, c)]
def Bn(w):
    iv = [1 / (w + 2 * m_) for m_ in range(J)]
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
nm = len(mem); nS = nm - 1
bb = np.array([float(tomp(b_arb[j] / b_arb[0]).real) for j in range(nm)])
t0 = time.time()
Gs = np.zeros((JTOP + 1, nm)); Gs[0] = bb                       # smooth members (divided by the value of psi_4 at t = 0) at the ring points
for j in range(1, JTOP + 1):
    ph = phi(Bn(acb(arb(0.5), 2 * arb.pi() * j / L)))
    Gs[j] = [float((ph[k] / b_arb[0]).real.mid()) for k in range(nm)]
pr("c = %d, edge R = 4 pi c = %.2f, ring points per R: %.2f; smooth members psi_4 ... psi_%d at the ring points 1 ... %d (%.1f R) in %.1f s" % (
    c, R, R * Lf / (2 * math.pi), mem[-1], JTOP, 2 * math.pi * JTOP / Lf / R, time.time() - t0))
# ---------------------------------------------------------------------------------------------------------------------
# 2. the new members (copied from edge2_family.py, section 3) and the stored weights
# ---------------------------------------------------------------------------------------------------------------------
cache = sorted(glob.glob(D + "edge2_smooth_c%d_J%d_T*.npz" % (c, Jmax)))
assert len(cache) == 1, "the stored smooth members of the family run were not found (or more than one file)"
Cc = np.load(cache[0]); zuse = Cc["zeros"]
g0 = 1.0 / math.sqrt(np.mean(Cc["ReB"][zuse > R, 0] ** 2))      # as in edge2_family.py: the guess has size 1 above the edge
gam_last = float(zuse[-1])
def centres(dphi):
    s = XLOW * R; res = []
    d0 = dphi / (0.5 * math.log(2.0))
    smax = SMAXX * R if SMAXX else 0.3 * gam_last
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
    for p_ in range(2, n + 1):
        if n % p_ == 0:
            m_ = n
            while m_ % p_ == 0:
                m_ //= p_
            return math.log(p_) if m_ == 1 else 0.0
    return 0.0
sM, aM = centres(DPM); sS, aS = centres(DPS)
blocks = [("M", 1, "c", sM, aM)]
for n in range(2, c):
    kind = "P" if mangoldt(n) > 0 else "O"
    blocks.append((kind, n, "c", sS, aS))
    if c % n != 0:
        blocks.append((kind, n, "a", sS, aS))
def newvals(t, n, kind, s, a):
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
blocks = sorted(blocks, key=lambda b: order1.index(b[0]))
bstart = np.cumsum([0] + [2 * len(b[3]) for b in blocks])
nNew = int(bstart[-1])
nu_all = np.concatenate([newvals(np.array([0.0]), b[1], b[2], b[3], b[4])[0] for b in blocks]) / g0
W = np.load(D + "edge2_family_c%d%s.npz" % (c, TAG))
fam_json = json.load(open(D + "edge2_family_c%d%s.json" % (c, TAG)))
final = "S+M+P+O" if "w_SMPO" in W.files else "S+M+P"
tj = 2 * math.pi * np.arange(JTOP + 1) / Lf
sgn = np.where(np.arange(JTOP + 1) % 2 == 0, 1.0, -1.0)
def family_coeffs(name):
    """xi_j / xi_0 of the family state 'name' for j = 0 ... JTOP  (= (-1)^j F(t_j)/F(0))"""
    w = W["w_" + name.replace("+", "")]
    assert len(w) == nS + nNew, "the stored weights do not fit the members built here (%d against %d)" % (len(w), nS + nNew)
    a_s, beta = w[:nS], w[nS:]
    f = Gs[:, 0] + (Gs[:, 1:] - bb[1:][None, :] * Gs[:, [0]]) @ a_s
    if np.any(beta):
        acc = np.zeros(JTOP + 1)
        for i, b in enumerate(blocks):
            bt = beta[bstart[i]:bstart[i + 1]]
            if np.any(bt):
                acc += newvals(tj, b[1], b[2], b[3], b[4]) @ bt
        f = f + acc / g0 - float(nu_all @ beta) * Gs[:, 0]
    return sgn * f
states = {}          # name -> (array of xi_j/xi_0 for j = 0 ... its own top, label)
states["even guess"] = sgn * Gs[:, 0]
for nme in ("S", final):
    states["family " + nme] = family_coeffs(nme)
info = {}
for p_ in paths:
    d = json.load(open(p_))
    xs = d.get("xi", d.get("xi_unit")); N = len(xs) - 1
    x0 = mp.mpf(xs[0])
    arr = np.array([float(mp.mpf(v) / x0) for v in xs[:JTOP + 1]])
    states["matrix %d" % N] = arr
    info["matrix %d" % N] = {"N": N, "ln_eps": float(mp.log(mp.mpf(d.get("smallest_eigenvalue", d.get("eps")))))}
mnames = [k for k in states if k.startswith("matrix")]
fname = "family " + final
pr("family run: edge2_family_c%d%s (%d smooth weights, %d new weights, centres up to %.1f R = ring point %d); states compared: %s" % (
    c, TAG, nS, nNew, sM[-1] / R, int(sM[-1] * Lf / (2 * math.pi)), ", ".join(mnames)))
res = {"c": c, "jtop": JTOP, "states": list(states)}
# ---------------------------------------------------------------------------------------------------------------------
# 3. below the edge: the extra factor
# ---------------------------------------------------------------------------------------------------------------------
def jx(xx):
    return max(1, int(round(xx * R * Lf / (2 * math.pi))))
def shapes(j):
    xr = 2 * math.pi * j / Lf / R; pp = math.asin(xr)
    return xr, -math.log(math.cos(pp / 2)), -0.25 * math.log(math.cos(pp))
def Dof(name, j):
    if j >= len(states[name]):
        return float("nan")
    r_ = states[name][j] / states["even guess"][j]
    return math.log(r_) if r_ > 0 else float("nan")
jfit = [j for j in range(1, jx(0.9) + 1) if 0.04 < 2 * math.pi * j / Lf / R < 0.62]
vv = np.array([-math.tan(math.asin(2 * math.pi * j / Lf / R) / 2) ** 2 for j in jfit])
def vfit(name):
    Dv = np.array([Dof(name, j) for j in jfit]); ok = np.isfinite(Dv)
    A_ = np.array([-vv[ok] - vv[ok] ** 3 / 3, -vv[ok] ** 2]).T
    cf = np.linalg.lstsq(A_, Dv[ok], rcond=None)[0]
    return float(2 * cf[0]), float(cf[1] / cf[0])
pr("")
pr("1. BELOW THE EDGE: the extra factor D = ln(state / even guess) at ring points.  s1 = -ln cos(p/2) (form A), s2 = -(1/4) ln cos p (form B).")
pr("   check of this script: delta(x = 0.1) of the family built here = %.4f; stored by the family run: %.4f" % (
    Dof(fname, jx(0.1)) / shapes(jx(0.1))[1], [f_ for f_ in fam_json["families"] if f_["name"] == final and abs(f_["mu"] - 0.03) < 1e-9][0]["delta01"]))
cmp_names = mnames + ["family S", fname]
pr("   state              delta(0.1)   D/s1 at x = 0.3, 0.6, 0.8 over its value at 0.1    D/s2 the same              2 c_1     c_2/c_1  (series in v, as in edge2_family.py)")
below = {}
for nme in cmp_names:
    j1 = jx(0.1); d1 = Dof(nme, j1) / shapes(j1)[1]; d2 = Dof(nme, j1) / shapes(j1)[2]
    ra = [Dof(nme, jx(xx)) / shapes(jx(xx))[1] / d1 for xx in (0.3, 0.6, 0.8)]
    rb = [Dof(nme, jx(xx)) / shapes(jx(xx))[2] / d2 for xx in (0.3, 0.6, 0.8)]
    c1, c21 = vfit(nme)
    pr("   %-16s   %.4f       %.3f  %.3f  %.3f                                 %.3f  %.3f  %.3f          %.4f    %+.3f" % (nme, d1, ra[0], ra[1], ra[2], rb[0], rb[1], rb[2], c1, c21))
    below[nme] = {"delta01": d1, "A": ra, "B": rb, "2c1": c1, "c2_over_c1": c21}
res["below"] = below
# ---------------------------------------------------------------------------------------------------------------------
# 4. above the edge: the coefficients block by block
# ---------------------------------------------------------------------------------------------------------------------
pr("")
pr("2. ABOVE THE EDGE: the coefficients xi_j / xi_0 in blocks of x = t_j / R.")
pr("   'size' = sum of (xi_j/xi_0)^2 in the block, divided by the same sum for the even guess.")
pr("   'follows' = correlation of the family with the matrix state over the block, and sum (family - matrix)^2 / sum matrix^2.")
xb = [(1.0, 1.3), (1.3, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 8.0), (8.0, 12.0), (12.0, 16.0), (16.0, 20.0), (20.0, 30.0)]
xj = 2 * math.pi * np.arange(JTOP + 1) / Lf / R
pr("   block of x     points   size: " + "   ".join("%-12s" % n_ for n_ in cmp_names) + "   | family follows: " + "   ".join("%-18s" % n_ for n_ in mnames))
blk_rows = []
for lo, hi in xb:
    sel = np.nonzero((xj >= lo) & (xj < hi))[0]
    if len(sel) < 5:
        continue
    sg_ = np.sum(states["even guess"][sel] ** 2)
    line = "   %5.1f-%5.1f    %5d          " % (lo, hi, len(sel)); row = {"lo": lo, "hi": hi, "n": int(len(sel))}
    for n_ in cmp_names:
        if sel[-1] < len(states[n_]):
            v = np.sum(states[n_][sel] ** 2) / sg_; line += "%-12.4f   " % v; row["size " + n_] = float(v)
        else:
            line += "%-12s   " % "-"
    line += "|                 "
    for n_ in mnames:
        if sel[-1] < len(states[n_]):
            a_, b_ = states[fname][sel], states[n_][sel]
            corr = np.sum(a_ * b_) / math.sqrt(np.sum(a_ ** 2) * np.sum(b_ ** 2)); rs = np.sum((a_ - b_) ** 2) / np.sum(b_ ** 2)
            line += "%.4f  %.4f      " % (corr, rs); row["follows " + n_] = [float(corr), float(rs)]
        else:
            line += "%-18s " % "-"
    pr(line); blk_rows.append(row)
res["blocks"] = blk_rows
pr("   norm sum 1 + 2 sum_j (xi_j/xi_0)^2 over the ring points up to the top of each state: " + ",  ".join(
    "%s %.6f" % (n_, 1 + 2 * np.sum(states[n_][1:] ** 2)) for n_ in cmp_names))
# ---------------------------------------------------------------------------------------------------------------------
# 5. the places where the running mean of j^2 xi_j changes sign  (functions copied from experiments/exp32h_sign_places.py)
# ---------------------------------------------------------------------------------------------------------------------
def lead(x):
    w = math.acosh(x)
    return math.exp(-w) - math.cosh(w) * math.log1p(math.exp(-2.0 * w))
def m(d, n, x, r0):
    return 2 * d * lead(x) - (2 * n + 1) / (4 * math.pi) * math.asin(1 / x) + r0
def place(d, n, k):
    r0 = 0.07
    x = None
    for _ in range(30):
        lo, hi = 1.0001, 1e5
        if m(d, n, lo, r0) < k:
            return None
        for _ in range(200):
            mid_ = math.sqrt(lo * hi)
            if m(d, n, mid_, r0) > k:
                lo = mid_
            else:
                hi = mid_
        x = lo
        r0 = math.atan(math.pi / (2 * math.log(x * 4 * math.pi * d / (2 * math.pi)))) / (2 * math.pi)
    return x
def crossings(y, start):
    N = len(y) - 1
    sm = np.full(N + 1, np.nan)
    for q_ in range(start, N + 1):
        h = max(3, int(0.04 * q_))
        if q_ + h > N:
            break
        sm[q_] = y[q_ - h:q_ + h + 1].mean()
    cross = []
    for q_ in range(1, N):
        if np.isfinite(sm[q_]) and np.isfinite(sm[q_ + 1]) and sm[q_] * sm[q_ + 1] < 0:
            cross.append(q_ + abs(sm[q_]) / (abs(sm[q_]) + abs(sm[q_ + 1])))
    groups = []
    for x in cross:                       # crossings closer than 3% are one place (odd number) or noise (even number)
        if groups and x / groups[-1][-1] < 1.03:
            groups[-1].append(x)
        else:
            groups.append([x])
    last = start
    for q_ in range(N, 0, -1):
        if np.isfinite(sm[q_]):
            last = q_
            break
    return [float(np.median(g_)) for g_ in groups if len(g_) % 2 == 1], last, sm
pred = {k: place(c, 4, k) * 2 * c * Lf for k in range(1, 40) if place(c, 4, k)}
pr("")
pr("3. THE PLACES WITH NO WEIGHT: sign changes of the running mean of j^2 xi_j (window +-4%, as in exp32h_sign_places.py).")
pr("   formula (level formula of F29.7, nothing fitted): " + "   ".join("k=%d: %.0f" % (k, pred[k]) for k in sorted(pred) if k <= 6))
pr("   state               top of the running mean    places found (place / formula = ratio)")
places = {}; smooths = {}
for n_ in ["even guess"] + cmp_names:
    y = states[n_] * np.arange(len(states[n_])) ** 2
    cr, last, sm = crossings(y, int(2 * c * Lf * 1.05))
    rows = []
    for x in cr:
        k, Np = min(pred.items(), key=lambda kv: abs(math.log(kv[1] / x)))
        rows.append({"N": x, "k": k, "formula": Np, "ratio": x / Np})
    low = sorted([r_ for r_ in rows if r_["k"] <= 6], key=lambda r_: -r_["k"])
    pr("   %-16s    %5d                      " % (n_, last) + "   ".join("k=%d: %.0f / %.0f = %.3f" % (r_["k"], r_["N"], r_["formula"], r_["ratio"]) for r_ in low))
    places[n_] = rows; smooths[n_] = sm
res["places"] = places; res["formula"] = {str(k): v for k, v in pred.items() if k <= 12}
# the running mean itself at some ring points (shows how level j^2 xi_j is after the last place)
pr("")
pr("   running mean of j^2 xi_j / xi_0 at some ring points j (in units of 1e-3 x its largest size above the edge in the family):")
ref = np.nanmax(np.abs(smooths[fname])) * 1e-3
jl = sorted(set(int(v) for v in [0.5 * pred[1], 0.75 * pred[1], 0.9 * pred[1], pred[1], 1.1 * pred[1], 1.25 * pred[1], 1.5 * pred[1], 1.75 * pred[1], 0.92 * JTOP / 1.0] if v < JTOP / 1.04))
pr("   j (j / last formula place):   " + "   ".join("%5d (%.2f)" % (j, j / pred[1]) for j in jl))
for n_ in ["even guess"] + cmp_names:
    sm = smooths[n_]
    pr("   %-16s            " % n_ + "   ".join(("%+12.1f" % (sm[j] / ref)) if (j < len(sm) and np.isfinite(sm[j])) else "%12s" % "-" for j in jl))
res["running_mean"] = {n_: [float(smooths[n_][j]) if (j < len(smooths[n_]) and np.isfinite(smooths[n_][j])) else None for j in jl] for n_ in smooths}
res["running_mean_j"] = jl
json.dump(res, open(D + "edge2_coeffs_c%d%s.json" % (c, TAG), "w"), indent=1)
import resource
pr("")
pr("total time %.1f s; largest memory use of this process %.0f MB" % (time.time() - t_start, resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6))
out.close()
