"""(A') Computer-assisted certification for the prolate model (model A) at cut-off c.

What is certified (ball arithmetic, python-flint arb; every number is an enclosure):
  1. chi_0 and chi_4 (prolate eigenvalues, gamma = 2 pi c) lie in tiny intervals [x_lo, x_hi]:
     the number of eigenvalues of the even Legendre (Jacobi) matrix J below x is counted exactly by the
     signs of the LDL^T pivots of J - x (Sylvester), with a proof that all pivots beyond index i0 are
     positive (see the report).  Count(x_lo) = j, Count(x_hi) = j + 1  =>  exactly one eigenvalue, chi_{2j}.
  2. For chi in that interval, the solution of the prolate equation regular at z = 1 with value 1 there is
         psi(z)/psi(1) = sum_k c_k u^k,  u = 1 - z,
         2 (j+1)^2 c_{j+1} = (j(j+1) - chi + gamma^2) c_j - 2 gamma^2 c_{j-1} + gamma^2 c_{j-2},   c_0 = 1.
     Its Mellin transform is EXACTLY  mu(w) := m(w)/psi(1) = sum_k c_k B(w, k+1)  (B = Beta function),
     the series converging for Re w > 0.  Tail: |c_k| <= A q^k for k >= K (proved by induction, see report),
     and |B(w, k+1)| <= 1/Re(w), so the tail is at most A q^(K+1) / ((1-q) Re w).
  3. Model A: G_A(t) = | m_comb(1/2+it) / M[h](1/2+it) | / | m_comb(1/2) / M[h](1/2) |,
         m_comb = mu_4(1) mu_0(w) - mu_0(1) mu_4(w)    (zero-integral combination; psi_n(1) scale drops out),
         M[h](w) = (w(w-1)/2) pi^(-w/2) Gamma(w/2)     (Riemann's h, constant 1/4 dropped: it cancels).
     Then B_c = max over ring points t_j = 2 pi j / ln c (j >= 1, x = t/(4 pi c) <= 0.9) of
         | ln G_A(t_j) - c g(x) - f1(x) |,   f1 = -(9/2) ln cos(p/2) - (1/2) ln cos p,  sin p = x.
Output: a1_certify_c<c>.txt
"""
import sys, math, time
sys.path.insert(0, "results/exp25_theory")
from flint import arb, acb, ctx
import prolate as P

def legendre_exact(gamma, K):
    g2 = gamma * gamma
    a, b = [], []
    for i in range(K):
        k = 2 * i
        a.append(arb(k * (k + 1)) + g2 * arb(2 * k * (k + 1) - 1) / arb((2 * k + 3) * (2 * k - 1)))
        b.append(g2 * arb((k + 1) * (k + 2)) / (arb(2 * k + 3) * (arb((2 * k + 1) * (2 * k + 5))).sqrt()))
    return a, b

def sturm_count(gamma, x, log):
    """Exact number of eigenvalues of the infinite even Jacobi matrix below x (x an exact arb point)."""
    # find i0 with k = 2 i0: k(k+1) - x >= 2 gamma^2 / 3 (then all later pivots are positive, see report)
    i0 = 1
    while not (arb((2 * i0) * (2 * i0 + 1)) - x >= 2 * gamma * gamma / 3):
        i0 += 1
    a, b = legendre_exact(gamma, i0 + 400)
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
        # start of the analytic induction: i >= i0 and p_i >= (a_i - x)/2
        if i >= i0 and p >= (a[i] - x) / 2:
            i0 = i
            break
        i += 1
    return neg, i0

def frobenius(gamma, chi, prec_target_bits):
    """Coefficients c_k of psi/psi(1) in u = 1 - z, plus a certified geometric tail bound (A, q, K)."""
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
            # factor bound for all jj >= K: 1/(2q) + (|chi - g2|/q + 2 g2/q^2 + g2/q^3) / (2 (K+1)^2) <= 1 ?
            fac = 1 / (2 * q) + ((chi - g2).abs_upper() / q + 2 * g2 / q ** 2 + g2 / q ** 3) / (2 * arb(K + 1) ** 2)
            if fac <= 1:
                A = max((c[K - i].abs_upper() / q ** (K - i)) for i in range(3))
                tail = A * q ** (K + 1) / (1 - q)
                if tail.mid() != 0 and float((tail / 1).log()) < -prec_target_bits * 0.6931 * 0.9 + 5:
                    return c, A, q, K

def mellin(c, A, q, K, w):
    """mu(w) = sum_k c_k B(w, k+1), with certified tail added as a ball radius."""
    B = 1 / w           # B(w, 1)
    tot = acb(0)
    for k in range(len(c)):
        tot += c[k] * B
        B = B * (k + 1) / (w + k + 1)
    sig = w.real
    tail = A * q ** (len(c)) / ((1 - q) * sig)    # sum_{k >= len(c)} A q^k / sig
    rad = tail.abs_upper()
    return tot + acb(arb(0, rad), arb(0, rad))

def run(c):
    t0 = time.time()
    out = open("results/exp25_theory/a1_certify_c%d.txt" % c, "w")
    def log(s):
        out.write(s + "\n"); out.flush(); print("c=%d: %s" % (c, s), flush=True)
    S = P.setup(c, verbose=False)            # numerical eigenpairs (only used as starting guesses)
    digits = int(1.4 * float(S["gamma"]) / 2.3026) + 150
    ctx.prec = int(3.33 * digits) + 64
    gamma = 2 * arb.pi() * c
    log("gamma = 2 pi c, working precision %d bits" % ctx.prec)
    mus = {}
    for name, j in (("0", 0), ("4", 2)):
        chi_num = S[name]["chi"]
        eps = arb(10) ** (-(S["dps"] - 60))
        xlo = arb(chi_num.mid()) - eps
        xhi = arb(chi_num.mid()) + eps
        nlo, i0 = sturm_count(gamma, xlo, log)
        nhi, _ = sturm_count(gamma, xhi, log)
        ok = (nlo == j and nhi == j + 1)
        log("n=%s: Sturm counts below x_lo, x_hi = %d, %d (need %d, %d) -> %s; interval width 2e-%d; i0=%d"
            % (name, nlo, nhi, j, j + 1, "CERTIFIED" if ok else "FAILED", S["dps"] - 60, i0))
        if not ok:
            raise SystemExit("certification of chi failed")
        chi = arb((xlo.mid() + xhi.mid()) / 2, (xhi.mid() - xlo.mid()) / 2)
        cc, A, q, K = frobenius(gamma, chi, ctx.prec)
        log("n=%s: Frobenius series length %d, tail constant A = %s, q = 0.6" % (name, len(cc), A.str(5)))
        mus[name] = (cc, A, q, K)
    def mu(name, w):
        cc, A, q, K = mus[name]
        return mellin(cc, A, q, K, w)
    one = acb(1)
    m0_1, m4_1 = mu("0", one), mu("4", one)
    def mcomb(w):
        return m4_1 * mu("0", w) - m0_1 * mu("4", w)
    def Mh(w):
        return w * (w - 1) / 2 * (-(w / 2) * arb.pi().log()).exp() * (w / 2).gamma()
    half = acb(arb(1) / 2)
    ref = (mcomb(half) / Mh(half)).abs_upper(), (mcomb(half) / Mh(half)).abs_lower()
    lnref = (mcomb(half) / Mh(half)).abs_lower().log().union((mcomb(half) / Mh(half)).abs_upper().log())
    L = arb(c).log()
    worst = arb(0); worst_x = 0
    rows = []
    j = 1
    while True:
        t = 2 * arb.pi() * j / L
        x = t / (4 * arb.pi() * c)
        if x > arb("0.9"):
            break
        w = acb(arb(1) / 2, t)
        r = mcomb(w) / Mh(w)
        lnG = r.abs_lower().log().union(r.abs_upper().log()) - lnref
        p = x.asin()
        g = 2 * arb.pi() * (x * p + (1 - x * x).sqrt() - 1)
        f1 = -arb(9) / 2 * (p / 2).cos().log() - (p.cos()).log() / 2
        d = lnG - c * g - f1
        rows.append((float(x.mid()), d))
        if d.abs_upper() > worst:
            worst = d.abs_upper(); worst_x = float(x.mid())
        j += 1
    log("ring points checked: %d (x from %.4f to %.4f)" % (len(rows), rows[0][0], rows[-1][0]))
    for xx in (0.1, 0.3, 0.5, 0.7, 0.8, 0.9):
        k = min(range(len(rows)), key=lambda i: abs(rows[i][0] - xx))
        log("  x = %.4f : ln G_A - c g - f1 in %s  (c times it ~ %.4f)" % (rows[k][0], rows[k][1].str(8), c * float(rows[k][1].mid())))
    maxrad = max(float(d.rad()) for _, d in rows)
    log("CERTIFIED: |ln G_A(t_j) - c g(x_j) - f1(x_j)| <= B_c = %s for all ring points with x <= 0.9 (largest at x = %.4f); largest ball radius %.1e"
        % (worst.str(6), worst_x, maxrad))
    log("time %.0f s" % (time.time() - t0))

if __name__ == "__main__":
    run(int(sys.argv[1]))
