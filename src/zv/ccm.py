"""Connes-Consani-Moscovici (CCM) approximation of the zeta zeros.

Reference: A. Connes, C. Consani, H. Moscovici, "Zeta Spectral Triples",
arXiv:2511.22755 (called CCM below).  Equation numbers were obtained by
counting the numbered displays of the arXiv TeX source; the names in
backquotes are the TeX labels, which are the unambiguous reference.

The construction, for a cutoff c > 1 (lambda^2 = c, L = log c) and a
truncation N:

1.  T = matrix of the Weil quadratic form QW_lambda restricted to the span
    E_N of V_n(u) = L^{-1/2} exp(2 pi i n log(lambda u)/L), |n| <= N
    (CCM section 4 and eq. (5.1) `formN`).  T = W_{0,2} - W_R - sum_p W_p.
2.  xi = eigenvector of the smallest eigenvalue of T (must be simple, and
    xi must be even: xi_{-n} = xi_n), CCM Theorem 1.1 / 5.10.
3.  The approximating zeros are the real zeros of
        xihat(z) = 2 L^{-1/2} sin(zL/2) sum_j xi_j / (z - 2 pi j/L)
    (CCM eq. (5.25) `four`), i.e. the spectrum of the operator
    D_log^{(lambda,N)} inside E_N (CCM Theorem 5.10 (iii)).

Everything is computed in Arb ball arithmetic (python-flint), so every
returned number carries a rigorous error radius *given* the formulas above:
the matrix entries are enclosures, the eigenpair is certified by Arb's
eigen-solver, and each zero is certified by an interval Newton step.

This module contains no quadrature: the archimedean term is evaluated from
closed forms (digamma, trigamma and geometrically convergent series with a
rigorous tail bound).  `arch_offdiag_quad` / `arch_diag_quad` give an
independent numerical-integration check of those closed forms.
"""
from __future__ import annotations

import contextlib
from fractions import Fraction

from flint import acb, acb_mat, arb, arb_mat, ctx, fmpq

__all__ = [
    "working_precision", "prime_powers", "weil_tables", "weil_matrix",
    "parity_blocks", "certified_spectrum", "ground_state",
    "ground_state_fast", "ccm_zeros",
    "true_zeros", "run_cutoff", "arch_offdiag_quad", "arch_diag_quad",
    "xihat_factor",
]


# --------------------------------------------------------------------------
# small helpers
# --------------------------------------------------------------------------
@contextlib.contextmanager
def working_precision(bits: int):
    """Temporarily set the Arb working precision (in bits)."""
    old = ctx.prec
    ctx.prec = int(bits)
    try:
        yield
    finally:
        ctx.prec = old


def _as_fraction(cutoff) -> Fraction:
    if isinstance(cutoff, Fraction):
        return cutoff
    if isinstance(cutoff, int):
        return Fraction(cutoff)
    if isinstance(cutoff, str):
        return Fraction(cutoff)
    raise TypeError("cutoff must be an int, a Fraction or a decimal string "
                    "(exact rational), not a float")


def _arb_from_fraction(q: Fraction) -> arb:
    return arb(fmpq(q.numerator, q.denominator))


def prime_powers(cutoff):
    """Prime powers 1 < k = p^j <= cutoff, as a list of (k, p).

    These are the only integers with von Mangoldt Lambda(k) = log p != 0,
    i.e. the terms of the prime sum (CCM eq. (4.3), label `bomp`).
    """
    c = _as_fraction(cutoff)
    n = int(c)  # floor
    sieve = bytearray([1]) * (n + 1)
    out = []
    for p in range(2, n + 1):
        if sieve[p]:
            for q in range(p * p, n + 1, p):
                sieve[q] = 0
            k = p
            while k <= c:
                out.append((k, p))
                k *= p
    out.sort()
    return out


def _mag_upper(x: arb) -> arb:
    """An exact-ish positive arb that is >= |x| (used as an error radius)."""
    return arb(x.abs_upper())


# --------------------------------------------------------------------------
# step 1: the matrix of the Weil quadratic form
# --------------------------------------------------------------------------
def weil_tables(cutoff, N: int):
    """Tables from which every matrix entry of QW_lambda^N is assembled.

    Uses the current Arb precision.  With L = log(cutoff), w_n = 2 pi n / L
    and rho(x) = e^{x/2}/(e^x - e^{-x}) (CCM section 4.3):

      alpha[n] = (1/pi) int_0^L sin(w_n x) rho(x) dx                (n >= 0)
      gamma[n] = int_0^L (cos(w_n x) - e^{-x/2}) rho(x) dx + w(L)   (n >= 0)
      beta[n]  = (1/L) int_0^L x cos(w_n x) rho(x) dx               (n >= 0)
      psin[n]  = (1/pi) sum_k Lambda(k) k^{-1/2} sin(w_n log k)     (n >= 0)
      pdiag[n] = sum_k Lambda(k) k^{-1/2} 2 (1 - log k / L) cos(w_n log k)
      u[n], v[n]: W_{0,2}(n,m) = pref * (u[n] u[m] - v[n] v[m])  (rank two)

    where w(L) = (gamma_E + log 4pi)/2 - (1/2) log((e^L+1)/(e^L-1)) is the
    boundary part of Weil's principal value (CCM eq. `weinfty`).

    The three integrals are evaluated by expanding
    rho(x) = sum_{k>=0} exp(-(2k+1/2) x), integrating term by term, and
    summing the part not multiplied by exp(-(2k+1/2)L) in closed form with
    digamma / trigamma (this is CCM Proposition 4.2, `computearch`; the
    remaining geometric series, which CCM write as 2F1 and Lerch Phi, are
    summed directly with a rigorous tail bound).
    """
    c = _as_fraction(cutoff)
    if c <= 1:
        raise ValueError("cutoff must be > 1")
    prec = ctx.prec
    L = _arb_from_fraction(c).log()
    pi = arb.pi()
    two_pi_over_L = 2 * pi / L
    w = [two_pi_over_L * n for n in range(N + 1)]
    w2 = [x * x for x in w]

    # ---- geometric series  sum_k e^{-(2k+1/2)L} * (rational in c_k, w) ----
    # number of terms so that the tail is below 2^-(prec+20)
    Lf = float(L.mid())
    K = int((prec + 40) * 0.6931471805599453 / (2 * Lf)) + 3
    S1 = [arb(0)] * (N + 1)   # sum e_k w/(c_k^2+w^2)
    S2 = [arb(0)] * (N + 1)   # sum e_k w^2/(c_k (c_k^2+w^2))
    S3 = [arb(0)] * (N + 1)   # sum e_k [(c_k^2-w^2)/(c_k^2+w^2)^2 + L c_k/(c_k^2+w^2)]
    q = (-2 * L).exp()
    ek = (-L / 2).exp()
    for k in range(K):
        ck = arb(4 * k + 1) / 2
        ck2 = ck * ck
        for n in range(N + 1):
            d = ck2 + w2[n]
            inv = 1 / d
            S1[n] = S1[n] + ek * w[n] * inv
            S2[n] = S2[n] + ek * w2[n] * inv / ck
            S3[n] = S3[n] + ek * ((ck2 - w2[n]) * inv * inv + L * ck * inv)
        ek = ek * q
    # rigorous tail: every bracket is bounded by 4 + 2L for c_k >= 1/2, so
    # |tail| <= (4 + 2L) e^{-(2K+1/2)L} / (1 - e^{-2L});  `ek` is now that power.
    tail = _mag_upper((4 + 2 * L) * ek / (1 - q))
    tail_ball = arb(0, tail)
    S1 = [s + tail_ball for s in S1]
    S2 = [s + tail_ball for s in S2]
    S3 = [s + tail_ball for s in S3]

    # ---- closed-form parts (digamma / trigamma at 1/4 + i pi n / L) ----
    quarter = arb(1) / 4
    psi_quarter = quarter.digamma()
    eL2 = (L / 2).exp()
    # c(L) + w(L): closed form displayed after CCM eq. (4.11) (`corectc`)
    cw = (((eL2 - 1) / (eL2 + 1)).log() / 2 + eL2.atan() - pi / 4
          + arb.const_euler() / 2 + (8 * pi).log() / 2)
    alpha, gam, beta = [], [], []
    for n in range(N + 1):
        z = acb(quarter, pi * n / L)
        psi = z.digamma()
        psi1 = z.polygamma(1)
        alpha.append((psi.imag / 2 - S1[n]) / pi)
        icos1 = -(psi.real - psi_quarter) / 2 + S2[n]   # int (cos - 1) rho
        gam.append(icos1 + cw)
        beta.append((psi1.real / 4 - S3[n]) / L)

    # ---- primes ----
    psin = [arb(0)] * (N + 1)
    pdiag = [arb(0)] * (N + 1)
    pp = prime_powers(c)
    for k, p in pp:
        y = arb(k).log()
        coef = arb(p).log() / arb(k).sqrt()
        hat = 2 * (1 - y / L)
        for n in range(N + 1):
            s, co = (w[n] * y).sin_cos()
            psin[n] = psin[n] + coef * s
            pdiag[n] = pdiag[n] + coef * hat * co
    psin = [x / pi for x in psin]

    # ---- pole term W_{0,2}, CCM Lemma 4.1 (label `hh`) ----
    sh = (L / 4).sinh()
    pref = 32 * L * sh * sh
    fourpi = 4 * pi
    u, v = [], []
    for n in range(N + 1):
        den = L * L + (fourpi * n) ** 2
        u.append(L / den)
        v.append(fourpi * n / den)

    return {"L": L, "N": N, "alpha": alpha, "gamma": gam, "beta": beta,
            "psin": psin, "pdiag": pdiag, "u": u, "v": v, "pref": pref,
            "prime_powers": pp, "series_terms": K,
            "series_tail_bound": tail.str(3, radius=False)}


def _entry_tables(tab, use_pole=True, use_arch=True, use_primes=True):
    """Fold the tables into (B, diag): tau[n][m] = pole(n,m) + (B_n-B_m)/(n-m)."""
    N = tab["N"]
    zero = arb(0)
    B, diag = [], []
    for n in range(N + 1):
        b = zero
        d = zero
        if use_arch:
            b = b + tab["alpha"][n]
            d = d - 2 * tab["gamma"][n] + 2 * tab["beta"][n]
        if use_primes:
            b = b + tab["psin"][n]
            d = d - tab["pdiag"][n]
        B.append(b)
        diag.append(d)
    return B, diag


def weil_matrix(cutoff, N: int, tables=None, **parts):
    """(2N+1) x (2N+1) matrix tau[n,m] = QW_lambda(V_n, V_m), index i = n + N.

    tau = W_{0,2} - W_R - sum_p W_p  (CCM eqs. (3.10) `bombtest` and (4.1)
    `weilformbase`), with
      W_{0,2}(n,m)  CCM Lemma 4.1 (`hh`),
      W_R(n,m)      CCM Proposition 4.3 (`bigmatrix`),
      W_p(n,m)      CCM eq. (4.3) (`bomp`) with q(U_n,U_m) of Lemma 2.3.
    The off-diagonal entries have the divided-difference form
    (b_n - b_m)/(n - m) of CCM Lemma 5.1 (the rank-two pole term has it too,
    with b_n proportional to n/(L^2 + 16 pi^2 n^2); it is kept separate here).
    """
    tab = tables if tables is not None else weil_tables(cutoff, N)
    B, diag = _entry_tables(tab, **{"use_" + k: v for k, v in parts.items()})
    use_pole = parts.get("pole", True)
    u, v, pref = tab["u"], tab["v"], tab["pref"]

    def sgn(n):
        return -1 if n < 0 else 1

    rows = []
    for n in range(-N, N + 1):
        an = abs(n)
        Bn = sgn(n) * B[an]
        vn = sgn(n) * v[an]
        row = []
        for m in range(-N, N + 1):
            am = abs(m)
            val = arb(0)
            if use_pole:
                val = pref * (u[an] * u[am] - vn * sgn(m) * v[am])
            if n == m:
                val = val + diag[an]
            else:
                val = val + (Bn - sgn(m) * B[am]) / (n - m)
            row.append(val)
        rows.append(row)
    return arb_mat(rows)


def parity_blocks(cutoff, N: int, tables=None):
    """Even ((N+1)x(N+1)) and odd (NxN) blocks of the matrix.

    T commutes with gamma: V_n -> V_{-n} (CCM Lemma 5.2).  In the
    orthonormal bases
        e_0 = V_0, e_n = (V_n + V_{-n})/sqrt2      (even)
        o_n = (V_n - V_{-n})/sqrt2                 (odd), n = 1..N
    the blocks are E[n,m] = tau[n,m] + tau[n,-m] (with sqrt2 / 1 weights in
    row/column 0) and O[n,m] = tau[n,m] - tau[n,-m].
    """
    tab = tables if tables is not None else weil_tables(cutoff, N)
    B, diag = _entry_tables(tab)
    u, v, pref = tab["u"], tab["v"], tab["pref"]
    sqrt2 = arb(2).sqrt()

    def tau(n, m):  # n >= 0, any m
        am = abs(m)
        s = -1 if m < 0 else 1
        val = pref * (u[n] * u[am] - v[n] * s * v[am])
        if n == m:
            return val + diag[n]
        return val + (B[n] - s * B[am]) / (n - m)

    E = [[None] * (N + 1) for _ in range(N + 1)]
    E[0][0] = tau(0, 0)
    for n in range(1, N + 1):
        E[0][n] = E[n][0] = sqrt2 * tau(0, n)
    Om = [[None] * N for _ in range(N)]
    for n in range(1, N + 1):
        for m in range(n, N + 1):
            a = tau(n, m)
            b = tau(n, -m)
            E[n][m] = E[m][n] = a + b
            Om[n - 1][m - 1] = Om[m - 1][n - 1] = a - b
    return arb_mat(E), (arb_mat(Om) if N > 0 else None)


# --------------------------------------------------------------------------
# step 2: spectrum and ground state
# --------------------------------------------------------------------------
def certified_spectrum(M: arb_mat, vectors: bool = False):
    """Certified eigenvalues (and optionally eigenvectors) of a real symmetric
    ball matrix, sorted increasingly.

    Arb isolates every eigenvalue of every matrix inside the ball matrix M in
    pairwise disjoint complex balls; since M is real symmetric the eigenvalues
    are real, so the real parts are rigorous enclosures.  Raises ValueError if
    the eigenvalues cannot be isolated at the current precision.
    """
    A = acb_mat(M)
    if vectors:
        E, R = A.eig(right=True)
    else:
        E, R = A.eig(), None
    order = sorted(range(len(E)), key=lambda i: float(E[i].real.mid()))
    vals = [E[i].real for i in order]
    for a, b in zip(vals, vals[1:]):
        if not (a < b):
            raise ValueError("eigenvalue enclosures are not separated")
    if not vectors:
        return vals
    n = M.nrows()
    vecs = [[R[r, i] for r in range(n)] for i in order]
    return vals, vecs


def ground_state(cutoff, N: int, tables=None):
    """Smallest eigenvalue of QW_lambda^N and its eigenvector, certified.

    Returns a dict with
      even_eigs, odd_eigs : certified increasing eigenvalue enclosures of the
                            two parity blocks (union = spectrum of tau),
      simple_even         : True iff the smallest eigenvalue of tau is proved
                            simple with even eigenvector (CCM Def. 5.3),
      xi                  : [xi_0, xi_1, ..., xi_N] with xi_{-n} = xi_n, the
                            eigenvector in the basis V_n normalised by
                            sum_{j=-N}^{N} xi_j = 1 (CCM eq. (5.4) `norxi`;
                            the zeros of xihat do not depend on the scale).
    """
    E, Om = parity_blocks(cutoff, N, tables)
    even_vals, even_vecs = certified_spectrum(E, vectors=True)
    odd_vals = certified_spectrum(Om) if Om is not None else []
    eps0 = even_vals[0]
    simple_even = bool(len(even_vals) < 2 or eps0 < even_vals[1])
    if odd_vals:
        simple_even = simple_even and bool(eps0 < odd_vals[0])
    x = even_vecs[0]                      # complex balls, arbitrary scale
    sqrt2 = arb(2).sqrt()
    # V-basis coefficients: xi_0 = x_0, xi_{+-n} = x_n / sqrt2
    s = x[0] + sqrt2 * sum(x[1:], acb(0))  # = sum_j xi_j
    xs = [xi / s for xi in x]
    # the normalised eigenvector is real (real symmetric matrix, simple real
    # eigenvalue), so its real part is a rigorous enclosure
    xi = [xs[0].real] + [c.real / sqrt2 for c in xs[1:]]
    imag_max = max(float(c.imag.abs_upper()) for c in xs)
    return {"even_eigs": even_vals, "odd_eigs": odd_vals,
            "simple_even": simple_even, "xi": xi,
            "imag_part_bound": imag_max}


def _positive_definite(rows) -> bool:
    """Rigorous test that a symmetric ball matrix is positive definite.

    `rows` is a list of lists of arb (only the upper triangle is used; it is
    overwritten).  Gaussian elimination without pivoting (LDL^T) in ball
    arithmetic: if every pivot ball is strictly positive then, by Sylvester's
    law of inertia, every symmetric matrix inside the ball matrix is positive
    definite.  Returns False if some pivot is not certified positive (the
    matrix may still be positive definite: raise the precision).
    """
    n = len(rows)
    for j in range(n):
        rj = rows[j]
        piv = rj[j]
        if not (piv > 0):
            return False
        inv = 1 / piv
        for i in range(j + 1, n):
            f = rj[i] * inv
            ri = rows[i]
            for k in range(i, n):
                ri[k] = ri[k] - f * rj[k]
    return True


def ground_state_fast(cutoff, N: int, tables=None, sep: int = 100):
    """Certified ground state without computing the whole spectrum.

    Same output convention as `ground_state` (keys even_eigs/odd_eigs hold
    only what is proved).  Method, with E/O the even/odd blocks:

    1. approximate ground vector x of E by inverse iteration (non-rigorous);
    2. mu = Rayleigh quotient, r = ||E x - mu x|| / ||x|| in ball arithmetic:
       E has an eigenvalue in [mu - r, mu + r];
    3. with sigma = sep * mu, prove by LDL^T (Sylvester inertia) that
       O - sigma and E - sigma + x x^T/||x||^2 are positive definite.  By
       rank-one interlacing E then has at most one eigenvalue <= sigma, so the
       eigenvalue of step 2 is the smallest eigenvalue of the whole matrix, it
       is simple, and its eigenvector is even (CCM Definition 5.3);
    4. Davis-Kahan: the unit eigenvector v satisfies
       ||x/||x|| - v|| <= sqrt2 * r / (sigma - mu), which is added as a ball
       radius to every component.

    Raises ValueError if a certification step fails at this precision.
    """
    E, Om = parity_blocks(cutoff, N, tables)
    n = E.nrows()
    # 1. inverse iteration on midpoints (start: constant mode)
    def normalised_mid(y):
        nrm = sum((y[i, 0] * y[i, 0] for i in range(n)), arb(0)).sqrt()
        return arb_mat(n, 1, [(y[i, 0] / nrm).mid() for i in range(n)])

    def rayleigh(xv):
        Ex = E * xv
        xx_ = sum((xv[i, 0] * xv[i, 0] for i in range(n)), arb(0))
        mu_ = sum((xv[i, 0] * Ex[i, 0] for i in range(n)), arb(0)) / xx_
        res2 = sum(((Ex[i, 0] - mu_ * xv[i, 0]) ** 2 for i in range(n)), arb(0))
        # upper bound first: the ball res2 may contain 0
        return xx_, mu_, arb((arb(res2.abs_upper()) / xx_).sqrt().abs_upper())

    Emid = arb_mat([[E[i, j].mid() for j in range(n)] for i in range(n)])
    eye = arb_mat([[1 if i == j else 0 for j in range(n)] for i in range(n)])
    # approximate inverse by floating-point LU (a ball-arithmetic inverse of
    # this ill-conditioned matrix loses several times log2(cond) bits)
    Einv = Emid.solve(eye, algorithm="approx")
    Einv_mid = arb_mat([[Einv[i, j].mid() for j in range(n)] for i in range(n)])
    x = normalised_mid(arb_mat(n, 1, [1] * n))
    tol = arb(2) ** (-(ctx.prec - 16))
    prev = None
    its = 0
    for its in range(1, 4000):
        y = normalised_mid(Einv_mid * x)
        diff = max((abs(y[i, 0] - x[i, 0]) for i in range(n)),
                   key=lambda t: t.abs_upper())
        x = y
        if diff < tol or (prev is not None and not (diff < prev / 2)):
            break
        prev = diff
    # polish with Rayleigh-quotient iteration (approximate shifted solves)
    # until the rigorous residual stops improving
    xx, mu, r = rayleigh(x)
    polish = 0
    for polish in range(1, 40):
        shifted = arb_mat([[Emid[i, j] - (mu.mid() if i == j else 0)
                            for j in range(n)] for i in range(n)])
        try:
            sol = shifted.solve(x, algorithm="approx")
        except ZeroDivisionError:
            break
        if not all(sol[i, 0].is_finite() for i in range(n)):
            break
        y = normalised_mid(sol)
        if y[0, 0] * x[0, 0] < 0:
            y = arb_mat(n, 1, [-y[i, 0] for i in range(n)])
        xx2, mu2, r2 = rayleigh(y)
        if not (r2 < r):
            break
        improved = r2 < r / 2
        x, xx, mu, r = y, xx2, mu2, r2
        if not improved:
            break
    # 2. Rayleigh quotient mu and residual r (rigorous: x is an exact vector)
    if not (mu > 0):
        raise ValueError("Rayleigh quotient not certified positive: "
                         "lowest eigenvalue not resolved or negative")
    sigma = arb((mu * sep).mid())
    if not (mu + r < sigma):
        raise ValueError("residual too large to separate the ground state")
    # 3. inertia certificates
    rows = [[E[i, j] - (sigma if i == j else 0) + x[i, 0] * x[j, 0] / xx
             for j in range(n)] for i in range(n)]
    if not _positive_definite(rows):
        raise ValueError("could not certify: even block has a single "
                         "eigenvalue below sigma")
    if Om is not None:
        m = Om.nrows()
        rows = [[Om[i, j] - (sigma if i == j else 0) for j in range(m)]
                for i in range(m)]
        if not _positive_definite(rows):
            raise ValueError("could not certify: odd block is above sigma")
    # 4. eigenvector enclosure
    s = arb(2).sqrt() * r / (sigma - mu - r)
    if not (s < 1):
        raise ValueError("eigenvector enclosure too wide")
    rad = arb(0, s.abs_upper())
    norm = xx.sqrt()
    v = [x[i, 0] / norm + rad for i in range(n)]
    sqrt2 = arb(2).sqrt()
    tot = v[0] + sqrt2 * sum(v[1:], arb(0))
    if tot.contains(0):
        raise ValueError("normalisation sum_j xi_j not separated from 0")
    xi = [v[0] / tot] + [c / (sqrt2 * tot) for c in v[1:]]
    eps0 = mu + arb(0, r)
    return {"even_eigs": [eps0], "odd_eigs": [],
            "simple_even": True, "xi": xi, "imag_part_bound": 0.0,
            "sigma": sigma, "residual": r, "inverse_iterations": its,
            "rqi_steps": polish}


# --------------------------------------------------------------------------
# step 3: zeros of the Fourier transform of xi
# --------------------------------------------------------------------------
def xihat_factor(xi, L, z):
    """S(z) = sum_{j=-N}^{N} xi_j / (z - 2 pi j / L) for an even xi.

    xihat(z) = 2 L^{-1/2} sin(zL/2) S(z)   (CCM eq. (5.25), label `four`).
    """
    d = 2 * arb.pi() / L
    z = acb(z)
    tot = xi[0] / z
    for n in range(1, len(xi)):
        dn = d * n
        tot = tot + xi[n] * 2 * z / (z * z - dn * dn)
    return tot


def ccm_zeros(xi, L, start_prec: int = 768):
    """All positive zeros of S(z) (= non-trivial positive spectrum of
    D_log^{(lambda,N)}), certified and sorted.

    With w = z^2, p_n = (2 pi n/L)^2 and sum_j xi_j = 1,
        z S(z) = g(w) = 1 + sum_{n=1}^{N} c_n / (w - p_n),   c_n = 2 xi_n p_n.
    The numerator of g is a monic polynomial of degree N, so g has exactly N
    zeros.  They are the eigenvalues of diag(p) - c 1^T (matrix determinant
    lemma); approximate eigenvalues are refined by Newton iteration and then
    each is certified by an interval Newton step on g, which proves there is
    exactly one zero in the returned ball.  N pairwise disjoint real balls
    then account for all zeros, which also proves they are all real and
    positive (as CCM Theorem 5.10 (iii) predicts).

    Returns (zeros, info): zeros = list of arb balls z_1 < z_2 < ... < z_N.
    Raises ValueError if the N zeros cannot all be certified.
    """
    N = len(xi) - 1
    d = 2 * arb.pi() / L
    p = [(d * n) ** 2 for n in range(1, N + 1)]
    c = [2 * xi[n] * p[n - 1] for n in range(1, N + 1)]

    def g_and_dg(wv):
        gv = arb(1)
        dg = arb(0)
        for cn, pn in zip(c, p):
            t = 1 / (wv - pn)
            gv = gv + cn * t
            dg = dg - cn * t * t
        return gv, dg

    def certify(starts):
        zs = []
        tiny = arb(2) ** (-(ctx.prec - 24))
        for w0 in starts:
            w0 = arb(w0.mid())
            # Newton polish in midpoint arithmetic
            for _ in range(100):
                gv, dg = g_and_dg(w0)
                step = gv / dg
                if not step.is_finite():
                    return None
                w0 = arb((w0 - step).mid())
                sm = abs(arb(step.mid()))
                # converged, or the step is below the enclosure noise of g
                if sm < abs(w0) * tiny or not (sm > step.rad()):
                    break
            gv, dg = g_and_dg(w0)
            if not (gv.is_finite() and dg.is_finite()) or dg.contains(0):
                return None
            r = (gv / dg).abs_upper() * 4 \
                + abs(w0).abs_upper() * arb(2) ** (-(ctx.prec - 16))
            Nw = None
            for _ in range(60):
                W = w0 + arb(0, r)
                _, dW = g_and_dg(W)
                if dW.is_finite() and not dW.contains(0):
                    cand = w0 - gv / dW
                    if W.contains_interior(cand):
                        Nw = cand
                        break
                r = r * 16
            if Nw is None or not (Nw > 0):
                return None
            zs.append(Nw.sqrt())
        zs.sort(key=lambda t: float(t.mid()))
        for a, b in zip(zs, zs[1:]):
            if not (a < b):
                return None       # two starts converged to the same zero
        return zs

    # approximate roots: eigenvalues of diag(p) - c 1^T (non-rigorous start,
    # computed at a reduced precision that is raised until all N zeros are
    # found and certified at the full precision)
    full = ctx.prec
    qr_prec = min(full, start_prec)
    while True:
        with working_precision(qr_prec):
            M = acb_mat([[(p[i].mid() if i == j else 0) - c[i].mid()
                          for j in range(N)] for i in range(N)])
            approx = M.eig(algorithm="approx")
            starts = [arb(e.real.mid()) for e in approx]
        zeros = certify(starts)
        if zeros is not None:
            break
        if qr_prec >= full:
            raise ValueError("could not isolate and certify all %d zeros" % N)
        qr_prec = min(full, 2 * qr_prec)
    return zeros, {"count": len(zeros), "start_prec_bits": qr_prec}


def true_zeros(count: int = 50):
    """Imaginary parts of the first `count` zeta zeros (certified balls)."""
    return [z.imag for z in acb.zeta_zeros(1, count)]


# --------------------------------------------------------------------------
# independent check of the archimedean closed forms by numerical integration
# --------------------------------------------------------------------------
def arch_offdiag_quad(cutoff, n: int, m: int, dps: int = 40):
    """W_R(V_n, V_m), n != m, by direct tanh-sinh quadrature of CCM eq. (4.4)
    (`weinfty`):  int_0^L omega(x) e^{x/2}/(e^x-e^{-x}) dx with
    omega = q(U_n,U_m) of CCM Lemma 2.3.  Non-rigorous (mpmath).  The
    integrand is written in a cancellation-free form near x = 0."""
    import mpmath as mp
    c = _as_fraction(cutoff)
    with mp.workdps(dps + 30):
        L = mp.log(mp.mpf(c.numerator) / c.denominator)
        am, an = 2 * mp.pi * m / L, 2 * mp.pi * n / L

        def f(x):
            if x == 0:
                return -1 / L                    # limit of omega(x)/(2x)
            # sin(am x) - sin(an x) = 2 cos((am+an)x/2) sin((am-an)x/2)
            om = 2 * mp.cos((am + an) * x / 2) * mp.sin((am - an) * x / 2) \
                / (mp.pi * (n - m))
            return om * mp.exp(x / 2) / (2 * mp.sinh(x))
        pts = mp.linspace(0, L, 2 * max(abs(n), abs(m)) + 3)
        return mp.quad(f, pts)


def arch_diag_quad(cutoff, n: int, dps: int = 40):
    """W_R(V_n, V_n) by direct tanh-sinh quadrature of CCM eq. (4.4), with
    omega(x) = 2 (1 - x/L) cos(2 pi n x/L), omega(0) = 2.  Non-rigorous."""
    import mpmath as mp
    c = _as_fraction(cutoff)
    with mp.workdps(dps + 30):
        L = mp.log(mp.mpf(c.numerator) / c.denominator)
        a = 2 * mp.pi * n / L

        def f(x):
            if x == 0:
                return mp.mpf(1) / 2 - 1 / L     # limit of the integrand
            om = 2 * (1 - x / L) * mp.cos(a * x)
            # e^{x/2} om - 2 = (e^{x/2}-1) om + (om - 2), and
            # om - 2 = -(2x/L) cos(ax) - 4 sin^2(ax/2): no cancellation
            num = mp.expm1(x / 2) * om - (2 * x / L) * mp.cos(a * x) \
                - 4 * mp.sin(a * x / 2) ** 2
            return num / (2 * mp.sinh(x))
        pts = mp.linspace(0, L, 2 * abs(n) + 3)
        integral = mp.quad(f, pts)
        eL = mp.exp(L)
        return integral + (mp.euler + mp.log(4 * mp.pi * (eL - 1) / (eL + 1)))


# --------------------------------------------------------------------------
# one full run
# --------------------------------------------------------------------------
def run_cutoff(cutoff, N: int = 120, prec: int = 1024, nzeros: int = 50,
               method: str = "full"):
    """Full CCM computation for one cutoff at one working precision.

    method = "full": certified full spectrum of both parity blocks (Arb eig);
    method = "fast": certified ground state only (`ground_state_fast`).
    Returns a dict of Arb balls.  Raises ValueError if any certification
    step fails at this precision (then raise `prec`).
    """
    with working_precision(prec):
        tab = weil_tables(cutoff, N)
        if method == "full":
            gs = ground_state(cutoff, N, tab)
        elif method == "fast":
            gs = ground_state_fast(cutoff, N, tab)
        else:
            raise ValueError("unknown method")
        if not gs["simple_even"]:
            raise ValueError("smallest eigenvalue not proved simple and even")
        zeros, zinfo = ccm_zeros(gs["xi"], tab["L"])
        gam = true_zeros(nzeros)
        errs = [abs(z - g) for z, g in zip(zeros, gam)]
        out = {
            "cutoff": str(_as_fraction(cutoff)), "N": N, "prec_bits": prec,
            "method": method,
            "L": tab["L"], "prime_powers": tab["prime_powers"],
            "series_terms": tab["series_terms"],
            "series_tail_bound": tab["series_tail_bound"],
            "even_eigs": gs["even_eigs"], "odd_eigs": gs["odd_eigs"],
            "simple_even": gs["simple_even"],
            "xi": gs["xi"], "zeros": zeros, "zeros_info": zinfo,
            "true_zeros": gam, "errors": errs,
        }
        for key in ("sigma", "residual", "inverse_iterations", "rqi_steps",
                    "imag_part_bound"):
            if key in gs:
                out[key] = gs[key]
        return out


def run_adaptive(cutoff, N: int = 120, prec: int = 1024, nzeros: int = 50,
                 method: str = "full", max_prec: int = 32768,
                 rel_radius: float = 1e-12):
    """`run_cutoff` with the precision doubled until every certification step
    succeeds and each of the first `nzeros` errors |z_k - gamma_k| is known
    to a relative radius below `rel_radius`.

    Returns (result, attempts) where attempts lists (prec, outcome) tried.
    """
    attempts = []
    while True:
        try:
            res = run_cutoff(cutoff, N, prec, nzeros, method)
        except (ValueError, ZeroDivisionError) as exc:
            attempts.append((prec, "failed: " + str(exc)))
        else:
            with working_precision(prec):
                worst = max(
                    (float((e.rad() / abs(e.mid())).abs_upper())
                     if e.mid() != 0 else float("inf"))
                    for e in res["errors"])
            if worst < rel_radius:
                attempts.append((prec, "ok"))
                return res, attempts
            attempts.append((prec, "radius too large (%.1e)" % worst))
        if prec >= max_prec:
            raise ValueError("no certified result up to %d bits: %r"
                             % (max_prec, attempts))
        prec *= 2
