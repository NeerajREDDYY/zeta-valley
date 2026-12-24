"""Second closed model (no fitted number): the side waves are left FREE and chosen to make the sum over the zeros small.

Far above the edge every even state has the transform  F(t) = 2 Re[ W(t) A(t) P(t) ],
    W = main wave of the even guess,   A = factor of the main wave (A = 1 for the guess),
    P(t) = 1 + sum_{2 <= n < c} b_n n^(-1/2 - it)      (side waves: kinks of the function at lambda/n and n/lambda),
and for the even CCM guess (and for every state of the family of edge_family.py) b_n = 1/2 for all n.
Mean over the zeta zeros near height t (Landau-Gonek; Omega = ln(t/2 pi)):
    < |P|^2 >  =  sum_n b_n^2/n  -  (2/Omega) sum_{n | m, n < m} b_n b_m Lambda(m/n)/m          (b_1 = 1).
(a) Minimum over the b_n:   b = M^-1 e_1 / (M^-1)_11,   minimum = 1/(M^-1)_11 =: mu(Omega).
    First order: b_n = Lambda(n)/Omega (prime powers only); second order: b_6 = 2 Lambda(2) Lambda(3)/Omega^2, ...
    These are exactly the weights of Botha's kink law (generation 1: c_n/ln t; generation 2: chain weights / ln^2 t).
(b) Szego problem for the main wave on the arcsec circle with the symbol  sigma_true = Omega x mu(Omega),
    Omega = ln(4c) - ln|1 - v|:   A = sigma_+(0)/sigma_+(v),   |A|^2 = G/sigma_true,   G = exp(mean of ln sigma_true).
    The even guess has the symbol  sigma_even = Omega <|P|^2> with b_n = 1/2:  a Omega - b,
    a = (3 + H)/4,  b = T1 + T2/2,  T1 = sum_{m<c} Lambda(m)/m,  T2 = S - T1   (H, S as in edge_szego.py).
    Energy of the true state / energy of the even guess  =  G / (mean of sigma_even).
Everything here is FORMAL (random phases: the term Re(W^2 A^2 P^2) is dropped; Landau-Gonek is used down to the edge).

Input (read only): edge_family_c{c}.json, edge_sidewaves.json.     Output: edge_szego2.txt, edge_szego2.json
Run:  PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_szego2.py
"""
import json, math, os
import numpy as np

D = "results/exp25_theory/"
out = open(D + "edge_szego2.txt", "w")
def pr(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.write(s + "\n")

def mangoldt(n):
    for p in range(2, n + 1):
        if n % p == 0:
            m = n
            while m % p == 0:
                m //= p
            return math.log(p) if m == 1 else 0.0
    return 0.0

def forms(c):
    """D = diag(1/n), T[n, m] = Lambda(m/n)/m for n | m, n < m (symmetric); n, m = 1 ... c-1"""
    K = c - 1
    Dg = np.diag([1.0 / n for n in range(1, c)])
    T = np.zeros((K, K))
    for n in range(1, c):
        for m in range(2 * n, c, n):
            T[n - 1, m - 1] = T[m - 1, n - 1] = mangoldt(m // n) / m
    return Dg, T

def side(c, Om):
    Dg, T = forms(c)
    Mi = np.linalg.inv(Dg - T / Om)
    b = Mi[:, 0] / Mi[0, 0]
    return 1.0 / Mi[0, 0], b

M = 2 ** 21
th = 2 * math.pi * (np.arange(M) + 0.5) / M
u = np.log(2 * np.abs(np.sin(th / 2)))
kk = np.arange(M // 2 + 1)

def szego_ls(ls):
    ck = (np.fft.rfft(ls) / M * np.exp(-1j * math.pi * kk / M)).real
    X = np.zeros(M, dtype=complex)
    X[1:M // 2] = ck[1:M // 2] * np.exp(1j * math.pi * kk[1:M // 2] / M)
    conj = (np.fft.ifft(X) * M).imag
    return ck, conj

def theta_of_x(x):
    return 4 * math.atan(math.exp(-math.acosh(x)))

sw = json.load(open(D + "edge_sidewaves.json")) if os.path.exists(D + "edge_sidewaves.json") else {}
res = {}
pr("SECOND CLOSED MODEL: free side waves (Landau-Gonek) + Szego problem for the main wave. No fitted number.")
pr("")
pr("1. SIDE WAVES of the true state far above the edge: measured (edge_sidewaves.txt) against the minimiser b_n/sqrt(n).")
pr("   (first order b_n = Lambda(n)/ln(t/2 pi): Botha's kink law.)  Classes with two values of n (n n' = c) are left out.")
for c in (5, 8, 13, 20, 30):
    if str(c) not in sw:
        continue
    for band, dct in sw[str(c)].items():
        lo, hi = [float(v) for v in band.split("-")]
        Om = math.log(2 * c * math.sqrt(lo * hi))
        mu, b = side(c, Om)
        rp, rpp, rc = [], [], []
        det = []
        for (n, ispp, g_, f_, t_) in dct["rows"]:
            if c % n == 0:
                continue
            pred = b[n - 1] / math.sqrt(n)
            lam = mangoldt(n)
            isprime = lam > 0 and abs(lam - math.log(n)) < 1e-12
            (rp if isprime else rpp if lam > 0 else rc).append(t_ / pred)
            det.append((n, t_, pred))
        line = "   c = %2d, x = %-7s ln(t/2pi) = %.2f:  measured/predicted, mean (smallest .. largest):  primes %.2f (%.2f .. %.2f)" % (
            c, band, Om, np.mean(rp), min(rp), max(rp))
        if rpp:
            line += ";  higher prime powers %.2f (%.2f .. %.2f)" % (np.mean(rpp), min(rpp), max(rpp))
        if rc:
            line += ";  other n %.2f (%.2f .. %.2f)" % (np.mean(rc), min(rc), max(rc))
        pr(line)
        res.setdefault("side", {})["%d %s" % (c, band)] = {"Om": Om, "primes": rp, "prime_powers": rpp, "other": rc, "detail": det}
pr("   Example, c = 20, x = 8 to 12 (n: measured / predicted):  " + ",  ".join("%d: %.3f / %.3f" % d_ for d_ in res.get("side", {}).get("20 8-12", {}).get("detail", [])))
pr("")
pr("2. THE MAIN WAVE and the valley.  sigma_true = Omega mu(Omega);  mu at the edge and far out; Szego numbers.")
pr("     c    mu(edge)  mu(x=10)   G_true    mean sigma_even   energy true/even: model   measured (N)       delta(x=0.1): model   measured")
allc = (5, 8, 13, 20, 30, 40, 50)
models = {}
for c in allc:
    Om = math.log(4 * c) - u
    ys = np.linspace(1e-4, 1 / math.log(2 * c), 300)
    mus = np.array([side(c, 1 / y)[0] for y in ys])
    mu_th = np.interp(1 / Om, ys, mus)
    ls = np.log(Om * mu_th)
    ck, conj = szego_ls(ls)
    H = sum(1.0 / n for n in range(1, c))
    S = sum((1.0 / n) * sum(mangoldt(k) / k for k in range(2, c) if n * k < c) for n in range(1, c))
    T1 = sum(mangoldt(m) / m for m in range(2, c)); T2 = S - T1
    a_ = (3 + H) / 4; b_ = T1 + T2 / 2
    mean_even = a_ * math.log(4 * c) - b_
    G = math.exp(ck[0])
    # the even family with A-members only (Szego with sigma_even), for comparison
    ck_e, conj_e = szego_ls(np.log(a_ * Om - b_))
    def lnA(v, ck=ck):
        return -np.sum(ck[1:4000] * v ** np.arange(1, 4000))
    p = math.asin(0.1); v01 = -math.tan(p / 2) ** 2; sh01 = -math.log(math.cos(p / 2))
    fam = json.load(open(D + "edge_family_c%d.json" % c))
    meas_ratio = fam["rho_true_N"] / fam["rho_guess_even"]
    b01 = min(fam["below"], key=lambda r: abs(r["x"] - 0.1))
    pr("  %5d   %.3f     %.3f     %.3f      %.3f              %.3f                  %.3f (%4d)        %.3f               %.3f" % (
        c, mus[-1], side(c, math.log(2 * c * 10))[0], G, mean_even, G / mean_even, meas_ratio, fam["N"], lnA(v01) / sh01, b01["true"]))
    models[c] = {"ck": ck, "conj": conj, "G": G, "Om": Om, "mu_th": mu_th, "ck_e": ck_e, "mean_even": mean_even, "a": a_, "b": b_}
    res[c] = {"G_true": G, "mean_sigma_even": mean_even, "energy_ratio_model": G / mean_even, "energy_ratio_measured": meas_ratio, "N": fam["N"],
              "delta_model": float(lnA(v01) / sh01), "delta_measured": b01["true"],
              "weights_true_model": [float(-ck[1]), float(ck[1] ** 2 / 2 - ck[2])],
              "weights_family_model_sigma_even": [float(-ck_e[1]), float(ck_e[1] ** 2 / 2 - ck_e[2])],
              "energy_ratio_family_model_sigma_even": float(math.exp(ck_e[0]) / mean_even)}
pr("   (the true states at c = 30, 40, 50 are stored at small N: their delta and energy are not the limits; see the report)")
pr("")
pr("   The same Szego calculation with the symbol of the EVEN GUESS (sigma_even = a Omega - b; members psi_8, psi_12, ... only):")
pr("     c     weight of psi_8, psi_12: model     exact family (edge_family)        energy/even guess: model   exact family A")
for c in allc:
    fam = json.load(open(D + "edge_family_c%d.json" % c))
    big = [f for f in fam["families"] if f["name"].startswith("A") and not f["name"].startswith("AQ")][-1]
    r = res[c]
    pr("  %5d      %+.4f  %+.4f                %+.4f  %+.4f  (%s)             %.4f                   %.4f" % (
        c, r["weights_family_model_sigma_even"][0], r["weights_family_model_sigma_even"][1], big["weights"][1], big["weights"][2], big["name"],
        r["energy_ratio_family_model_sigma_even"], big["rho"] / fam["rho_guess_even"]))
pr("")
pr("3. THE MAIN WAVE above the edge: (amplitude of the main wave, true state / even guess)^2, measured by the fit of")
pr("   edge_sidewaves.py, against |A|^2 = G_true/sigma_true; and the shift of the zeros of F (ring spacings).")
pr("     c    band of x    ln(t/2pi)   |A|^2 measured   model    kappa/ln(t/2pi)*  |  shift measured**   model")
for c in (5, 8, 13, 20, 30):
    if str(c) not in sw:
        continue
    fam = json.load(open(D + "edge_family_c%d.json" % c))
    m_ = models[c]
    kap = fam["rho_true_N"] / 3.3171
    for band, dct in sw[str(c)].items():
        lo, hi = [float(v) for v in band.split("-")]
        xm = math.sqrt(lo * hi); thm = theta_of_x(xm); Omm = math.log(2 * c * xm)
        amp2 = m_["G"] / (Omm * side(c, Omm)[0])
        shift = np.interp(thm, th, m_["conj"]) / math.pi
        ms = [b["d_even guess"] for b in fam.get("levels", []) if b["lo"] < hi and b["hi"] > lo and "d_even guess" in b]
        pr("  %5d   %-9s     %.2f        %.3f          %.3f      %.3f           |    %s        %+.3f" % (
            c, band, Omm, dct["main_true_over_guess"] ** 2, amp2, kap / Omm, ("%+.3f" % np.mean(ms)) if ms else "   -  ", shift))
        res.setdefault("main", {})["%d %s" % (c, band)] = [Omm, dct["main_true_over_guess"] ** 2, float(amp2), kap / Omm, float(np.mean(ms)) if ms else None, float(shift)]
pr("   * kappa = rho/3.317 of the same true state (one measured number per c; the form found in phase 3, T11)")
pr("   ** mean over the level bands of edge_levels_c{c}.txt that overlap this band (true zero minus zero of the even guess)")
pr("")
pr("4. BOTHA'S HADAMARD FORMULA + TAIL LAW against the stored energies of the true states.")
pr("   Hadamard: d eps/d L_B = -2 A^2 (L_B = (ln c)/2);  tail law: the part of eps above height T is 2 A^2/(pi T) for large T.")
pr("   With eps = rho delta_4 and delta_4 ~ c^4.5 e^(-4 pi c):  part of rho above x = T/(4 pi c)  =  rho (2/(pi x)) f,")
pr("   f = 1 - (4.5 + d ln rho/d ln c)/(4 pi c)   (the far end of the arcsec law (2/pi) arcsin(1/x), times f).")
pr("   Measured f per band = (energy of the true state at the zeros of the band)/(rho (2/pi)(1/x1 - 1/x2)); d ln rho/d ln c = 0.2 is used.")
pr("     c     f predicted    measured f per band (band of x: value)")
for c in (5, 8, 13, 20):
    fam = json.load(open(D + "edge_family_c%d.json" % c))
    xtop = 60.0
    fp = 1 - (4.5 + 0.2) / (4 * math.pi * c)
    vals = []
    for bnd in fam["bands"]:
        if "true" not in bnd or bnd["lo"] < 5:
            continue
        hi = min(bnd["hi"], xtop)
        fb = bnd["true"] / (fam["rho_true_N"] * (2 / math.pi) * (1 / bnd["lo"] - 1 / hi))
        vals.append((bnd["lo"], hi, fb))
    pr("  %5d      %.3f        " % (c, fp) + ",  ".join("%g-%g: %.2f" % v for v in vals) + "     mean %.2f" % np.mean([v[2] for v in vals]))
    res[c]["hadamard_tail"] = {"f_pred": fp, "bands": vals}
pr("   (the scatter from band to band, about 0.1, is the ripple of the side waves; Botha's own error term is of relative size 1/ln T)")
json.dump(res, open(D + "edge_szego2.json", "w"), indent=1, default=float)
out.close()
