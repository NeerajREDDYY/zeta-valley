"""A closed model with NO fitted number for the difference between the true lowest state and the (even) CCM guess,
and its test against the exact family calculation (edge_family.py) and against the stored true states.

The model (FORMAL; see writeup/phase3_edge.md, part A):
  * true state = Re[ B_1(rho) A(v) ],  A(v) = 1 + a_2 v + a_3 v^2 + ...  (admixtures of psi_8, psi_12, ... in edge units),
    v = -tan^2(p/2) below the edge (sin p = x), v = exp(i theta), theta = 4 arctan(e^-q) above it (cosh q = x), |1 - v| = 2/x.
  * energy = sum over the zeta zeros = integral over the circle of |A|^2 sigma(theta) d theta/2 pi   (random phases),
    sigma(theta) = (density of zeros) x (mean of |H_c(rho)|^2 at the zeros),  H_c(w) = sum_{n<c} n^-w.
  * two symbols are compared:
      "plain":  sigma = ln(t/2 pi) = ln(4c) - ln|1 - v|                       (main wave only; the model of T11)
      "LG":     sigma = H ln(t/2 pi) - 2 S = H [ Lam - ln|1 - v| ],  Lam = ln(4c) - 2S/H,
                H = sum_{n<c} 1/n,  S = sum_{n<c} (1/n) sum_{k>=2, nk<c} Lambda(k)/k   (Landau-Gonek formula for the zeros)
  * Szego: the minimum over A with A(0) = 1 is G = exp(mean of ln sigma), reached for A = sigma_+(0)/sigma_+(v):
      ln A(v) = - sum_{k>=1} c_k v^k,   ln sigma = sum_k c_k e^{ik theta}  (c_k = c_-k real).
    Consequences: weights a_2 = -c_1, a_3 = c_1^2/2 - c_2;  extra factor below the edge D(x) = ln A(-tan^2(p/2)),
    'delta' = D/(-ln cos(p/2));  above the edge |A|^2 = G/sigma (the 1/ln factor) and the zeros of F move up by
    (1/pi) sum c_k sin(k theta) ring spacings;  energy = (energy of the even guess) x G/(mean of sigma).

Input (read only): edge_family_c{c}.json, .npz (and edge_levels numbers inside the json, where they exist).
Output: edge_szego.txt, edge_szego.json.        Run:  PYTHONPATH=src ./.venv/bin/python results/exp25_theory/edge_szego.py
"""
import json, math, os
import numpy as np

D = "results/exp25_theory/"
out = open(D + "edge_szego.txt", "w")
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

def lg(c):
    H = sum(1.0 / n for n in range(1, c))
    S = sum((1.0 / n) * sum(mangoldt(k) / k for k in range(2, c) if n * k < c) for n in range(1, c))
    return H, S

M = 2 ** 21
th = 2 * math.pi * (np.arange(M) + 0.5) / M
u = np.log(2 * np.abs(np.sin(th / 2)))                       # ln|1 - v| on the circle
kk = np.arange(M // 2 + 1)

def szego(Lam):
    """outer function for sigma = Lam - ln|1 - v|; returns dict with c_k, ln G, and functions"""
    ls = np.log(Lam - u)
    ck = (np.fft.rfft(ls) / M * np.exp(-1j * math.pi * kk / M)).real
    lnG = ck[0]
    X = np.zeros(M, dtype=complex)
    X[1:M // 2] = ck[1:M // 2] * np.exp(1j * math.pi * kk[1:M // 2] / M)
    conj = (np.fft.ifft(X) * M).imag                          # sum_{k>=1} c_k sin(k theta_j)
    def lnA_real(v):                                          # v real in (-1, 0]
        K = 4000
        return -np.sum(ck[1:K] * v ** np.arange(1, K))
    def shift(theta):                                         # level shift in ring spacings (zeros of F move up)
        return np.interp(theta, th, conj) / math.pi
    def amp2(theta):                                          # |A|^2 = G / sigma
        return math.exp(lnG) / (Lam - math.log(2 * abs(math.sin(theta / 2))))
    return {"ck": ck, "lnG": lnG, "lnA": lnA_real, "shift": shift, "amp2": amp2, "Lam": Lam}

def theta_of_x(x):
    return 4 * math.atan(math.exp(-math.acosh(x)))

res = {}
pr("CLOSED MODEL (Szego / Toeplitz on the arcsec circle), no fitted number, against the exact family and the true states")
pr("")
pr("1. The symbol. H = sum_{n<c} 1/n;  S = sum_{n<c} (1/n) sum_{k>=2, nk<c} Lambda(k)/k;  Lam_LG = ln(4c) - 2S/H.")
pr("   For large c: 2S/H -> ln c - Euler gamma, so Lam_LG -> ln 4 + Euler gamma = %.4f (it does not grow with c)." % (math.log(4) + 0.5772156649))
pr("     c     ln(4c)     H        S        2S/H     Lam_LG    1/Lam_LG   1/ln(4c)")
cs = [5, 8, 13, 20, 30, 40, 50, 64, 100, 200, 1000]
for c in cs:
    H, S = lg(c)
    pr("  %5d   %.4f   %.4f   %.4f   %.4f   %.4f    %.4f     %.4f" % (c, math.log(4 * c), H, S, 2 * S / H, math.log(4 * c) - 2 * S / H, 1 / (math.log(4 * c) - 2 * S / H), 1 / math.log(4 * c)))

pr("")
pr("2. Check of the Landau-Gonek formula: mean of |H_c(rho)|^2 over the zeta zeros in bands of x = t/(4 pi c),")
pr("   measured (zeros used in edge_family.py) against  H - 2S/ln(t/2 pi)  at the mean height of the band.")
bands = [(1.0, 1.3), (1.3, 2.0), (2.0, 4.0), (4.0, 8.0), (8.0, 16.0), (16.0, 32.0), (32.0, 64.0)]
pr("     c    " + "   ".join("%5.1f-%-5.1f      " % b for b in bands))
for c in (5, 8, 13, 20, 30, 40, 50):
    f = D + "edge_family_c%d.npz" % c
    if not os.path.exists(f):
        continue
    z = np.load(f); t = z["zeros"]; h2 = np.abs(z["H"]) ** 2; R = 4 * math.pi * c
    H, S = lg(c)
    line = "  %5d   " % c; row = []
    for lo, hi in bands:
        m = (t >= lo * R) & (t < hi * R)
        if m.sum() < 20:
            line += "      -            "; continue
        meas = h2[m].mean(); err = h2[m].std() / math.sqrt(m.sum())
        pred = np.mean(H - 2 * S / np.log(t[m] / (2 * math.pi)))
        line += "%.2f+-%.2f / %.2f  " % (meas, err, pred); row.append([lo, hi, float(meas), float(err), float(pred)])
    pr(line); res.setdefault("LG_check", {})[c] = row
pr("   (first number measured with its error, second number the formula)")

pr("")
pr("3. Predictions of the model for the two symbols, and what the exact family and the true state give.")
xs_below = (0.1, 0.5, 0.8, 0.9)
for c in (5, 8, 13, 20, 30, 40, 50):
    H, S = lg(c)
    LamP = math.log(4 * c); LamL = LamP - 2 * S / H
    mods = {"plain": szego(LamP), "LG": szego(LamL)}
    fj = D + "edge_family_c%d.json" % c
    fam = json.load(open(fj)) if os.path.exists(fj) else None
    pr("")
    pr("  ---- c = %d:  Lam_plain = %.4f, Lam_LG = %.4f" % (c, LamP, LamL))
    row = {"Lam_plain": LamP, "Lam_LG": LamL}
    # weights
    line_m = {}
    for nme, m in mods.items():
        ck = m["ck"]
        a2 = -ck[1]; a3 = ck[1] ** 2 / 2 - ck[2]; a4 = -ck[3] + ck[1] * ck[2] - ck[1] ** 3 / 6
        row[nme] = {"a2": float(a2), "a3": float(a3), "a4": float(a4), "G_over_mean": float(math.exp(m["lnG"]) / m["Lam"])}
        pr("   model %-6s weights of psi_8, psi_12, psi_16: %+.4f %+.4f %+.4f     energy / energy of the even guess = G/mean(sigma) = %.4f" % (
            nme, a2, a3, a4, math.exp(m["lnG"]) / m["Lam"]))
    if fam:
        fa = {f["name"]: f for f in fam["families"]}
        big = [f for f in fam["families"] if f["name"].startswith("A") and not f["name"].startswith("AQ")][-1]
        pr("   exact family %-4s weights:                    %s     energy / even guess = %.4f" % (
            big["name"], " ".join("%+.4f" % w for w in big["weights"][1:4]), big["rho"] / fam["rho_guess_even"]))
        bq = fam["families"][-1]
        pr("   exact family %-4s (with quadrature members):                              energy / even guess = %.4f" % (bq["name"], bq["rho"] / fam["rho_guess_even"]))
        if "rho_true_N" in fam:
            pr("   TRUE state (N = %d):                                                      energy / even guess = %.4f" % (fam["N"], fam["rho_true_N"] / fam["rho_guess_even"]))
        row["exact"] = {"A_big": big["name"], "A_weights": big["weights"], "A_ratio": big["rho"] / fam["rho_guess_even"],
                        "AQ_ratio": bq["rho"] / fam["rho_guess_even"], "true_ratio": fam.get("rho_true_N", float("nan")) / fam["rho_guess_even"]}
    # below the edge
    pr("   'delta' = D(x)/(-ln cos(p/2)) below the edge:")
    pr("        x      model plain   model LG    " + ("family A2   family %-4s   true state" % big["name"] if fam else ""))
    for xx in xs_below:
        p = math.asin(xx); v = -math.tan(p / 2) ** 2; sh = -math.log(math.cos(p / 2))
        line = "      %.2f      %.4f       %.4f    " % (xx, mods["plain"]["lnA"](v) / sh, mods["LG"]["lnA"](v) / sh)
        if fam:
            b = min(fam["below"], key=lambda r: abs(r["x"] - xx))
            line += "  %.4f      %s       %s" % (b.get("A2", float("nan")), ("%.4f" % b[big["name"]]) if big["name"] in b else "   -  ",
                                                ("%.4f" % b["true"]) if "true" in b else "  -")
        pr(line)
    # above the edge: size
    if fam:
        pr("   above the edge, AT THE ZEROS: (energy of the true state)/(energy of the even guess) per band, against |A|^2 = G/sigma")
        pr("       band of x      measured    model plain   model LG    family %s" % fam["families"][-1]["name"])
        last = fam["families"][-1]["name"]
        for b in fam["bands"]:
            if b["lo"] < 1.6 or "true" not in b:
                continue
            xm = math.sqrt(b["lo"] * b["hi"]); thm = theta_of_x(xm)
            pr("     %6.2f-%6.2f     %.3f       %.3f         %.3f       %.3f" % (b["lo"], b["hi"], b["true"] / b["even guess"],
               mods["plain"]["amp2"](thm), mods["LG"]["amp2"](thm), b[last] / b["even guess"] if last in b else float("nan")))
            row.setdefault("size_zeros", []).append([b["lo"], b["hi"], b["true"] / b["even guess"], mods["plain"]["amp2"](thm), mods["LG"]["amp2"](thm)])
    if fam and "levels" in fam:
        pr("   above the edge, LEVELS: zero of the true F minus zero of the even guess (ring spacings), and the size of the wave on a fine grid")
        pr("       band of x      shift measured   model plain   model LG   first order 1/(4 ln(t/2pi))  |  size measured (grid)   plain    LG")
        for b in fam["levels"]:
            xm = math.sqrt(b["lo"] * b["hi"]); thm = theta_of_x(xm)
            if "d_even guess" not in b:
                continue
            pr("     %6.2f-%6.2f       %+.3f          %+.3f        %+.3f        %+.3f                    |      %.3f             %.3f    %.3f" % (
                b["lo"], b["hi"], b["d_even guess"], mods["plain"]["shift"](thm), mods["LG"]["shift"](thm),
                0.25 / math.log(xm * 2 * c), b.get("size_even guess", float("nan")), mods["plain"]["amp2"](thm), mods["LG"]["amp2"](thm)))
            row.setdefault("levels", []).append([b["lo"], b["hi"], b["d_even guess"], float(mods["plain"]["shift"](thm)), float(mods["LG"]["shift"](thm)),
                                                 b.get("size_even guess"), mods["plain"]["amp2"](thm), mods["LG"]["amp2"](thm)])
    res[c] = row
json.dump(res, open(D + "edge_szego.json", "w"), indent=1)
out.close()
