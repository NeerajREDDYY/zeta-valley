"""(A') Computer-assisted certified statements, ball arithmetic (python-flint arb). Extends a1_certify.py.

For cut-off c (gamma = 2 pi c) and n in {0, 1, 2, 4} this script certifies:
 1. chi_n lies in a tiny interval (Sturm count of the even/odd Legendre matrix; proof of the count in the report, A'1).
 2. mu_n(w) := m_n(w)/psi_n(1) = sum_k c_k B(w, k+1)  (Frobenius series at z = 1, tail bounded rigorously).
 3. Theorem 1 remainder at ring points t_j = 2 pi j / ln c with 0.1 <= x = t/(4 pi c) <= 0.9:
        theta_n(t) = ln|mu_n(1/2+it)| - [ gamma (cos p + p sin p - (pi/2) sin p) - ln(2 gamma)
                                          - (1/2) ln(sin p cos p) + (kappa_n/4) ln tan(p/2) ],   sin p = x, kappa_n = chi_n/gamma;
    prints a certified bound for max |theta_n|.
 4. Connection constants (even n): K_n = ln|psi_n(0)/psi_n(1)| - ln( |H_n(0)| e^gamma / (2^(2n+1) sqrt(pi) gamma^((n+1)/2)) ),
    (odd n):  K_n = ln|psi_n'(0)/psi_n(1)| - ln( |H_n'(0)| e^gamma / (2^(2n+1) sqrt(pi) gamma^(n/2)) ).
 5. Model A (zero-integral combination of n = 0 and 4 against Riemann's function):
        B_c = max over ring points with x <= 0.9 of | ln G_A(t_j) - c g(x_j) - f1(x_j) |.
Output: a2_certify_c<c>.txt
"""
import sys, math, time
sys.path.insert(0, "results/exp25_theory")
from flint import arb, acb, ctx
import pm

def legendre_exact(gamma, K, e):
    g2 = gamma * gamma
    a, b = [], []
    for i in range(K):
        k = 2 * i + e
        a.append(arb(k * (k + 1)) + g2 * arb(2 * k * (k + 1) - 1) / arb((2 * k + 3) * (2 * k - 1)))
        b.append(g2 * arb((k + 1) * (k + 2)) / (arb(2 * k + 3) * (arb((2 * k + 1) * (2 * k + 5))).sqrt()))
    return a, b

def sturm_count(gamma, x, e):
    """Exact number of eigenvalues below x of the infinite Jacobi matrix of parity e (x an exact number)."""
    i0 = 1
    while not (arb((2 * i0 + e) * (2 * i0 + e + 1)) - x >= 2 * gamma * gamma / 3):
        i0 += 1
    a, b = legendre_exact(gamma, i0 + 400, e)
    p = a[0] - x
    neg = 0
    i = 0
    while True:
        if i > 0:
            p = a[i] - x - b[i - 1] * b[i - 1] / p
        if p.contains(0):
            raise RuntimeError("pivot ball contains 0 at i=%d" % i)
        if p < 0:
            neg += 1
        if i >= i0 and p >= (a[i] - x) / 2:
            return neg, i
        i += 1

def frobenius(gamma, chi, bits):
    g2 = gamma * gamma
    c = [arb(1), (g2 - chi) / 2]
    q = arb("0.6")
    j = 1
    while True:
        nxt = ((arb(j * (j + 1)) - chi + g2) * c[j] - 2 * g2 * c[j - 1] + (g2 * c[j - 2] if j >= 2 else arb(0))) / arb(2 * (j + 1) ** 2)
        c.append(nxt)
        j += 1
        K = j
        if K > 50 and K % 50 == 0:
            fac = 1 / (2 * q) + ((chi - g2).abs_upper() / q + 2 * g2 / q ** 2 + g2 / q ** 3) / (2 * arb(K + 1) ** 2)
            if fac <= 1:
                A = max((c[K - i].abs_upper() / q ** (K - i)) for i in range(3))
                tail = A * q ** (K + 1) / (1 - q)
                if float(arb(tail.abs_upper()).log().mid()) < -bits * 0.6931 * 0.9 + 5:
                    return c, A, q

def mellin(cc, A, q, w):
    B = 1 / w
    tot = acb(0)
    for k in range(len(cc)):
        tot += cc[k] * B
        B = B * (k + 1) / (w + k + 1)
    rad = (A * q ** (len(cc)) / ((1 - q) * w.real)).abs_upper()
    return tot + acb(arb(0, rad), arb(0, rad))

def lnabs(z):
    return z.abs_lower().log().union(z.abs_upper().log())

def run(c):
    t0 = time.time()
    out = open("results/exp25_theory/a2_certify_c%d.txt" % c, "w")
    def log(s):
        out.write(s + "\n"); out.flush(); print("c=%d: %s" % (c, s), flush=True)
    ns = (0, 1, 2, 4)
    S = pm.setup(c, ns=ns, verbose=False)                 # numerical eigenvalues: starting guesses only
    digits = int(1.4 * float(S["gamma"]) / 2.3026) + 150
    ctx.prec = int(3.33 * digits) + 64
    gamma = 2 * arb.pi() * c
    log("gamma = 2 pi c = %s..., working precision %d bits" % (gamma.str(12, radius=False), ctx.prec))
    mus = {}; chis = {}
    for n in ns:
        e = n % 2
        wdt = arb(10) ** (-(S["dps"] - 60))
        xlo = arb(S[n]["chi"].mid()) - wdt
        xhi = arb(S[n]["chi"].mid()) + wdt
        nlo, i0 = sturm_count(gamma, xlo, e)
        nhi, _ = sturm_count(gamma, xhi, e)
        ok = (nlo == n // 2 and nhi == n // 2 + 1)
        log("n=%d: eigenvalue counts below x_lo, x_hi = %d, %d (need %d, %d) -> %s; chi_n in [x_lo, x_hi], width 2e-%d, chi_n/gamma = %s; induction start i0=%d"
            % (n, nlo, nhi, n // 2, n // 2 + 1, "CERTIFIED" if ok else "FAILED", S["dps"] - 60, (xlo / gamma).str(15, radius=False), i0))
        if not ok:
            raise SystemExit("certification of chi failed")
        chi = xlo.union(xhi)
        cc, A, q = frobenius(gamma, chi, ctx.prec)
        log("n=%d: Frobenius series length %d, tail constant A = %s, q = 0.6" % (n, len(cc), A.str(5)))
        mus[n] = (cc, A, q); chis[n] = chi
    mu = lambda n, w: mellin(*mus[n], w)
    # 4. connection constants
    for n in ns:
        cc, A, q = mus[n]
        tail = (A * q ** len(cc) * (len(cc) + 1) / (1 - q) ** 2).abs_upper()
        if n % 2 == 0:
            val = sum(cc, arb(0)) + arb(0, tail)                       # psi_n(0)/psi_n(1)
            H = {0: 1, 2: 2, 4: 12}[n]
            pred = arb(H) * gamma.exp() / (arb(2) ** (2 * n + 1) * arb.pi().sqrt() * gamma ** (arb(n + 1) / 2))
        else:
            val = sum((k * x for k, x in enumerate(cc)), arb(0)) + arb(0, tail)     # -psi_n'(0)/psi_n(1)
            H = {1: 2}[n]                                                # H_1'(0) = 2
            pred = arb(H) * gamma.exp() / (arb(2) ** (2 * n + 1) * arb.pi().sqrt() * gamma ** (arb(n) / 2))
        Kn = lnabs(acb(val)) - pred.log()
        log("n=%d: connection constant K_n in %s ;  gamma * K_n = %.5f" % (n, Kn.str(12), float(Kn.mid() * gamma.mid())))
    # 3. Theorem 1 remainder on ring points
    L = arb(c).log()
    for n in ns:
        kap = chis[n] / gamma
        worst = arb(0); wx = 0; cnt = 0; rows = []
        j = 1
        while True:
            t = 2 * arb.pi() * j / L
            x = t / (4 * arb.pi() * c)
            if x > arb("0.9"):
                break
            if x >= arb("0.1"):
                p = x.asin()
                main = gamma * (p.cos() + p * p.sin() - arb.pi() / 2 * p.sin()) - (2 * gamma).log() - (p.sin() * p.cos()).log() / 2 + kap / 4 * (p / 2).tan().log()
                th = lnabs(mu(n, acb(arb(1) / 2, t))) - main
                rows.append((float(x.mid()), th)); cnt += 1
                if th.abs_upper() > worst:
                    worst = arb(th.abs_upper()); wx = float(x.mid())
            j += 1
        sample = "; ".join("x=%.3f: %.6f" % (rows[k][0], float(rows[k][1].mid())) for k in sorted(set(min(range(len(rows)), key=lambda i: abs(rows[i][0] - xx)) for xx in (0.1, 0.3, 0.5, 0.7, 0.9))))
        log("n=%d: CERTIFIED |theta_n| <= %s at the %d ring points with 0.1 <= x <= 0.9 (largest at x = %.4f); gamma * bound = %.4f; samples theta: %s"
            % (n, worst.str(8), cnt, wx, float(worst.mid() * gamma.mid()), sample))
    # 5. model A
    one = acb(1)
    m0_1, m4_1 = mu(0, one), mu(4, one)
    mcomb = lambda w: m4_1 * mu(0, w) - m0_1 * mu(4, w)
    Mh = lambda w: w * (w - 1) / 2 * (-(w / 2) * arb.pi().log()).exp() * (w / 2).gamma()
    half = acb(arb(1) / 2)
    lnref = lnabs(mcomb(half) / Mh(half))
    worst = arb(0); wx = 0; rows = []
    j = 1
    while True:
        t = 2 * arb.pi() * j / L
        x = t / (4 * arb.pi() * c)
        if x > arb("0.9"):
            break
        w = acb(arb(1) / 2, t)
        lnG = lnabs(mcomb(w) / Mh(w)) - lnref
        p = x.asin()
        g = 2 * arb.pi() * (x * p + (1 - x * x).sqrt() - 1)
        f1 = -arb(9) / 2 * (p / 2).cos().log() - (p.cos()).log() / 2
        d = lnG - c * g - f1
        rows.append((float(x.mid()), d))
        if d.abs_upper() > worst:
            worst = arb(d.abs_upper()); wx = float(x.mid())
        j += 1
    for xx in (0.1, 0.3, 0.5, 0.7, 0.8, 0.9):
        k = min(range(len(rows)), key=lambda i: abs(rows[i][0] - xx))
        log("  model A, x = %.4f : ln G_A - c g - f1 in %s  (c times it = %.4f)" % (rows[k][0], rows[k][1].str(8), c * float(rows[k][1].mid())))
    log("CERTIFIED: |ln G_A(t_j) - c g(x_j) - f1(x_j)| <= B_c = %s at all %d ring points with x <= 0.9 (largest at x = %.4f); largest ball radius %.1e"
        % (worst.str(8), len(rows), wx, max(float(d.rad()) for _, d in rows)))
    log("time %.0f s" % (time.time() - t0))

if __name__ == "__main__":
    for a in sys.argv[1:]:
        run(int(a))
