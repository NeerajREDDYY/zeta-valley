"""CCM / Weil quadratic form for a general L-function (negative-control module).

`zv.ccm` implements the Connes-Consani-Moscovici (CCM, arXiv:2511.22755)
matrix for the Riemann zeta function.  This module builds the *same* matrix
from the data that the explicit formula actually uses:

    parity a in {0, 1}      gamma factor Gamma((s + a)/2)
    conductor q             completed function (q/pi)^(s/2) Gamma((s+a)/2) L(s)
    pole in {0, 1}          simple pole of L at s = 1 (zeta) or entire
    weights c_L(k)          -L'/L(s) = sum_k c_L(k) k^(-s), needed for 1 < k <= cutoff

For zeta: a = 0, q = 1, pole = 1, c_L = von Mangoldt, and the matrix is the
CCM matrix (regression-tested against `zv.ccm` in experiments/exp4).

Matrix (basis V_n, |n| <= N, L = log cutoff, w_n = 2 pi n / L, see
results/exp3/NOTES.md section 2 and results/exp4/NOTES.md section 2):

    tau = pole * W_{0,2} - W_R^{(q,a)} - sum_{1<k<=cutoff} c_L(k) k^{-1/2} q(U_n,U_m)(log k)

    W_R^{(q,a)}(F) = (gamma_E + log(pi/q)) G(0)
        + int_0^inf [ (G(x)+G(-x)) e^{(1/2-a)x} - 2 G(0) e^{-x} ] / (e^x - e^{-x}) dx,
    G(x) = F(e^x)   (Gauss's integral for digamma applied to
    (1/2pi) int Fhat(t) [log(q/pi) + Re psi((1/2+a)/2 + it/2)] dt = -W_R).

Closed forms, with s2 = (1 + 2a)/4, c_k = 2k + 1/2 + a, e_k = exp(-c_k L):

    W_R(n,m) = (alpha(m) - alpha(n)) / (n - m),                         n != m
    alpha(n) = (1/pi) [ (1/2) Im psi(s2 + i pi n/L) - sum_k e_k w_n/(c_k^2 + w_n^2) ]
    W_R(n,n) = log(pi/q) - Re psi(s2 + i pi n/L)
               - 2 sum_k e_k c_k/(c_k^2 + w_n^2) - 2 beta(n)
    beta(n)  = (1/L) [ (1/4) Re psi'(s2 + i pi n/L)
               - sum_k e_k ( (c_k^2 - w_n^2)/(c_k^2 + w_n^2)^2 + L c_k/(c_k^2 + w_n^2) ) ]

Everything downstream (parity blocks, ground state, zeros of the Fourier
transform of the ground state) is the code path of `zv.ccm`; the ground-state
certificate is generalised here so that it also works when the lowest
eigenvalue is not tiny, is negative, or belongs to the odd block.

The module also contains what is needed to compute the true zeros of an
L-function with periodic coefficients (Hurwitz zeta in Arb): the real
function on the critical line, zeros on the line (certified sign changes),
zero counts in rectangles (numerical argument principle) and zeros off the
line (Newton iteration).
"""
from __future__ import annotations

from fractions import Fraction

from flint import acb, acb_mat, arb, arb_mat, ctx

from . import ccm

__all__ = [
    "LSpec", "zeta_spec", "character_spec", "davenport_heilbronn_spec",
    "damaged_zeta_spec", "dh_kappa", "log_derivative_coeffs",
    "general_tables", "general_matrix", "ground_state_general",
    "zeros_general", "run_general", "run_general_adaptive",
    "inertia_below", "smallest_positive_even", "certified_complex_zeros",
    "refine_offline_zero",
    "periodic_L", "completed_L", "hardy_real", "online_zeros",
    "refine_online_zero", "count_zeros", "offline_zeros",
    "arch_quad_general", "arch_fourier_check",
]


# --------------------------------------------------------------------------
# specifications
# --------------------------------------------------------------------------
class LSpec:
    """Data of one input function.

    name        : identifier (used in cache keys)
    parity      : a in {0, 1}
    conductor   : q (positive integer)
    pole        : 1 if the pole term W_{0,2} is included, else 0
    weights     : callable(cutoff: Fraction) -> list of (k, arb) with the
                  coefficients c_L(k) of -L'/L for 1 < k <= cutoff, evaluated
                  at the current Arb precision (zero weights may be omitted)
    values      : None, or callable() -> list of arb: one period of the
                  Dirichlet coefficients a(1), ..., a(P) (current precision)
    """

    def __init__(self, name, parity, conductor, pole, weights, values=None,
                 description=""):
        self.name = name
        self.parity = int(parity)
        self.conductor = int(conductor)
        self.pole = int(pole)
        self.weights = weights
        self.values = values
        self.description = description


def _zeta_weights(cutoff):
    return [(k, arb(p).log()) for k, p in ccm.prime_powers(cutoff)]


def zeta_spec():
    return LSpec("zeta", 0, 1, 1, _zeta_weights, values=lambda: [arb(1)],
                 description="Riemann zeta")


def character_spec(name, values, parity, conductor):
    """Real primitive Dirichlet character given by one period of integer
    values chi(1..q).  c_L(k) = chi(k) Lambda(k) exactly."""
    vals = [int(v) for v in values]
    q = len(vals)

    def weights(cutoff):
        out = []
        for k, p in ccm.prime_powers(cutoff):
            ch = vals[(k - 1) % q]
            if ch:
                out.append((k, ch * arb(p).log()))
        return out

    return LSpec(name, parity, conductor, 0, weights,
                 values=lambda: [arb(v) for v in vals],
                 description="L(s, chi), chi = %r mod %d" % (vals, q))


def log_derivative_coeffs(avals, nmax):
    """c(1..nmax) with -L'/L = sum c(n) n^-s for L = sum a(n) n^-s, a(1) = 1:
    a(n) log n = sum_{d | n} c(d) a(n/d).  `avals(n)` returns a(n) as arb.
    Returns a list c with c[0] unused, c[1] = 0."""
    c = [arb(0)] * (nmax + 1)
    for n in range(2, nmax + 1):
        tot = avals(n) * arb(n).log()
        d = 2
        while d * d <= n:
            if n % d == 0:
                e = n // d
                tot = tot - c[d] * avals(e)
                if e != d:
                    tot = tot - c[e] * avals(d)
            d += 1
        c[n] = tot
    return c


def dh_kappa():
    """kappa = (sqrt(10 - 2 sqrt 5) - 2)/(sqrt 5 - 1) at the current precision."""
    r5 = arb(5).sqrt()
    return ((10 - 2 * r5).sqrt() - 2) / (r5 - 1)


def _dh_values():
    k = dh_kappa()
    return [arb(1), k, -k, arb(-1), arb(0)]


def davenport_heilbronn_spec():
    """Davenport-Heilbronn function: coefficients periodic mod 5,
    (1, kappa, -kappa, -1, 0); odd gamma factor, conductor 5, entire."""
    def weights(cutoff):
        vals = _dh_values()
        nmax = int(ccm._as_fraction(cutoff))
        c = log_derivative_coeffs(lambda n: vals[(n - 1) % 5], nmax)
        return [(k, c[k]) for k in range(2, nmax + 1)]

    return LSpec("dh", 1, 5, 0, weights, values=_dh_values,
                 description="Davenport-Heilbronn function (no Euler product)")


def damaged_zeta_spec(kind, p=None, m=None, scale=None):
    """Zeta form with damaged arithmetic (not the form of any L-function).

    kind = "drop":    all powers of the prime p removed
    kind = "scale":   every prime weight multiplied by `scale` (a Fraction)
    kind = "replace": the prime p replaced by the integer m (weights log m at
                      the powers of m, nothing at the powers of p)
    """
    if kind == "drop":
        name = "zeta_drop%d" % p

        def weights(cutoff):
            return [(k, arb(pp).log()) for k, pp in ccm.prime_powers(cutoff)
                    if pp != p]
    elif kind == "scale":
        sc = Fraction(scale)
        name = "zeta_scale%s" % str(sc).replace("/", "_")

        def weights(cutoff):
            f = arb(sc.numerator) / sc.denominator
            return [(k, f * arb(pp).log()) for k, pp in ccm.prime_powers(cutoff)]
    elif kind == "replace":
        name = "zeta_%dto%d" % (p, m)

        def weights(cutoff):
            c = ccm._as_fraction(cutoff)
            out = [(k, arb(pp).log()) for k, pp in ccm.prime_powers(cutoff)
                   if pp != p]
            k = m
            while k <= c:
                out.append((k, arb(m).log()))
                k *= m
            return sorted(out, key=lambda t: t[0])
    else:
        raise ValueError(kind)
    return LSpec(name, 0, 1, 1, weights, values=None,
                 description="damaged zeta: %s p=%r m=%r scale=%r" % (kind, p, m, scale))


# --------------------------------------------------------------------------
# the generalised matrix
# --------------------------------------------------------------------------
def general_tables(spec: LSpec, cutoff, N: int):
    """Tables in the format of `zv.ccm.weil_tables` (so that
    `zv.ccm.weil_matrix` / `parity_blocks` assemble the matrix): the
    archimedean diagonal W_R(n,n) is stored as gamma[n] = W_R(n,n)/2 with
    beta[n] = 0, and the pole prefactor is 0 when there is no pole."""
    c = ccm._as_fraction(cutoff)
    if c <= 1:
        raise ValueError("cutoff must be > 1")
    a = spec.parity
    prec = ctx.prec
    L = ccm._arb_from_fraction(c).log()
    pi = arb.pi()
    w = [2 * pi * n / L for n in range(N + 1)]
    w2 = [x * x for x in w]

    Lf = float(L.mid())
    K = int((prec + 40) * 0.6931471805599453 / (2 * Lf)) + 3
    S1 = [arb(0)] * (N + 1)   # sum e_k w/(c_k^2+w^2)
    S3 = [arb(0)] * (N + 1)   # sum e_k [(c_k^2-w^2)/(c_k^2+w^2)^2 + L c_k/(c_k^2+w^2)]
    S4 = [arb(0)] * (N + 1)   # sum e_k c_k/(c_k^2+w^2)
    qq = (-2 * L).exp()
    ek = (-(arb(1 + 2 * a) / 2) * L).exp()
    for k in range(K):
        ck = arb(4 * k + 1 + 2 * a) / 2
        ck2 = ck * ck
        for n in range(N + 1):
            inv = 1 / (ck2 + w2[n])
            S1[n] = S1[n] + ek * w[n] * inv
            S3[n] = S3[n] + ek * ((ck2 - w2[n]) * inv * inv + L * ck * inv)
            S4[n] = S4[n] + ek * ck * inv
        ek = ek * qq
    # every bracket is bounded by 4 + 2L (c_k >= 1/2)
    tail = ccm._mag_upper((4 + 2 * L) * ek / (1 - qq))
    tb = arb(0, tail)
    S1 = [s + tb for s in S1]
    S3 = [s + tb for s in S3]
    S4 = [s + tb for s in S4]

    s2 = arb(1 + 2 * a) / 4
    const = (pi / spec.conductor).log()
    alpha, wr_diag = [], []
    for n in range(N + 1):
        z = acb(s2, pi * n / L)
        psi = z.digamma()
        psi1 = z.polygamma(1)
        alpha.append((psi.imag / 2 - S1[n]) / pi)
        beta = (psi1.real / 4 - S3[n]) / L
        wr_diag.append(const - psi.real - 2 * S4[n] - 2 * beta)

    psin = [arb(0)] * (N + 1)
    pdiag = [arb(0)] * (N + 1)
    wts = spec.weights(c)
    for k, wt in wts:
        y = arb(k).log()
        coef = wt / arb(k).sqrt()
        hat = 2 * (1 - y / L)
        for n in range(N + 1):
            s, co = (w[n] * y).sin_cos()
            psin[n] = psin[n] + coef * s
            pdiag[n] = pdiag[n] + coef * hat * co
    psin = [x / pi for x in psin]

    sh = (L / 4).sinh()
    pref = 32 * L * sh * sh * spec.pole
    fourpi = 4 * pi
    u, v = [], []
    for n in range(N + 1):
        den = L * L + (fourpi * n) ** 2
        u.append(L / den)
        v.append(fourpi * n / den)

    return {"L": L, "N": N, "alpha": alpha,
            "gamma": [x / 2 for x in wr_diag], "beta": [arb(0)] * (N + 1),
            "wr_diag": wr_diag, "psin": psin, "pdiag": pdiag,
            "u": u, "v": v, "pref": pref, "weights": wts,
            "series_terms": K, "series_tail_bound": tail.str(3, radius=False)}


def general_matrix(spec: LSpec, cutoff, N: int, tables=None):
    tab = tables if tables is not None else general_tables(spec, cutoff, N)
    return ccm.weil_matrix(cutoff, N, tables=tab)


# --------------------------------------------------------------------------
# ground state: approximate spectrum + rigorous certificate, any sign
# --------------------------------------------------------------------------
def _mid_mat(M):
    n, m = M.nrows(), M.ncols()
    return arb_mat([[M[i, j].mid() for j in range(m)] for i in range(n)])


def _approx_spectrum(Mmid, vectors=False, index=0):
    """Approximate (non-rigorous) eigenvalues of a real symmetric midpoint
    matrix, sorted increasingly; optionally the eigenvector number `index`
    (default: of the smallest eigenvalue; `index` may be a callable taking the
    sorted eigenvalue list and returning the index)."""
    A = acb_mat(Mmid)
    if vectors:
        E, R = A.eig(right=True, algorithm="approx")
    else:
        E, R = A.eig(algorithm="approx"), None
    # exact ordering (floats underflow below 1e-308): arb comparison of midpoints
    order = sorted(range(len(E)), key=lambda i: _SortKey(E[i].real.mid()))
    vals = [arb(E[i].real.mid()) for i in order]
    if not vectors:
        return vals, None
    n = Mmid.nrows()
    if callable(index):
        index = index(vals)
        if index is None:
            return vals, None
    i0 = order[index]
    vec = arb_mat(n, 1, [R[r, i0].real.mid() for r in range(n)])
    return vals, vec


class _SortKey:
    """Total order on exact arb midpoints (floats underflow below 1e-308)."""
    __slots__ = ("x",)

    def __init__(self, x):
        self.x = arb(x)

    def __lt__(self, other):
        return bool(self.x < other.x)


def _rayleigh(M, x):
    """Rigorous Rayleigh quotient and residual bound for the exact vector x:
    returns (xx, mu, r) with an eigenvalue of every symmetric matrix inside
    the ball matrix M within [mu - r, mu + r]."""
    n = M.nrows()
    Mx = M * x
    xx = sum((x[i, 0] * x[i, 0] for i in range(n)), arb(0))
    mu = sum((x[i, 0] * Mx[i, 0] for i in range(n)), arb(0)) / xx
    res2 = sum(((Mx[i, 0] - mu * x[i, 0]) ** 2 for i in range(n)), arb(0))
    r = arb((arb(res2.abs_upper()) / xx).sqrt().abs_upper())
    return xx, mu, r


def _normalised_mid(y):
    n = y.nrows()
    nrm = sum((y[i, 0] * y[i, 0] for i in range(n)), arb(0)).sqrt()
    return arb_mat(n, 1, [(y[i, 0] / nrm).mid() for i in range(n)])


def _polish(M, Mmid, x):
    """Rayleigh-quotient iteration with approximate solves, until the
    rigorous residual stops improving.  Returns (x, xx, mu, r, steps)."""
    n = M.nrows()
    x = _normalised_mid(x)
    xx, mu, r = _rayleigh(M, x)
    steps = 0
    for steps in range(1, 40):
        shifted = arb_mat([[Mmid[i, j] - (mu.mid() if i == j else 0)
                            for j in range(n)] for i in range(n)])
        try:
            sol = shifted.solve(x, algorithm="approx")
        except ZeroDivisionError:
            break
        if not all(sol[i, 0].is_finite() for i in range(n)):
            break
        y = _normalised_mid(sol)
        big = max(range(n), key=lambda i: float(abs(x[i, 0]).mid()))
        if y[big, 0] * x[big, 0] < 0:
            y = arb_mat(n, 1, [-y[i, 0] for i in range(n)])
        xx2, mu2, r2 = _rayleigh(M, y)
        if not (r2 < r):
            break
        improved = r2 < r / 2
        x, xx, mu, r = y, xx2, mu2, r2
        if not improved:
            break
    return x, xx, mu, r, steps


def _shifted_rows(M, sigma, x=None, xx=None, kappa=None):
    n = M.nrows()
    if x is None:
        return [[M[i, j] - (sigma if i == j else 0) for j in range(n)]
                for i in range(n)]
    return [[M[i, j] - (sigma if i == j else 0) + kappa * x[i, 0] * x[j, 0] / xx
             for j in range(n)] for i in range(n)]


def ground_state_general(tab, n_report: int = 6):
    """Lowest eigenvalue of the matrix, with a certificate.

    1. approximate spectra of the even block E and the odd block O
       (floating QR at the working precision; non-rigorous);
    2. the block B containing the approximately lowest eigenvalue: polish its
       eigenvector x, rigorous Rayleigh quotient mu and residual r;
    3. sigma = midpoint between the lowest and the second lowest approximate
       eigenvalue of the whole matrix; LDL^T inertia certificates that the
       other block minus sigma and B - sigma + kappa x x^T/|x|^2 are positive
       definite.  By rank-one interlacing B has exactly one eigenvalue below
       sigma, so the lowest eigenvalue of the whole matrix is simple, lies in
       [mu - r, mu + r], and has the parity of B.

    Returns a dict:
      parity            "even" or "odd": parity of the certified ground state
      even_simple       True iff the ground state is certified simple and even
      eps               certified enclosure of the lowest eigenvalue
      sigma             separation level (all other eigenvalues exceed it)
      approx_even/odd   lowest `n_report` approximate eigenvalues of each block
      n_negative_even/odd  number of negative approximate eigenvalues
      xi                [xi_0..xi_N], sum_j xi_j = 1, enclosure of the
                        ground state when it is even; when it is odd, the
                        *approximate* lowest even eigenvector (not certified)
      xi_certified      whether xi is a certified enclosure
    Raises ValueError when a certification step fails at this precision.
    """
    N = tab["N"]
    E, Om = ccm.parity_blocks(None, N, tab)
    Emid, Omid = _mid_mat(E), _mid_mat(Om)
    ev_e, vec_e = _approx_spectrum(Emid, vectors=True)
    ev_o, vec_o = _approx_spectrum(Omid, vectors=True)
    even_lowest = bool(ev_e[0] < ev_o[0])
    if even_lowest:
        B, Bmid, x0, other = E, Emid, vec_e, Om
        second = ev_e[1] if ev_e[1] < ev_o[0] else ev_o[0]
        lowest = ev_e[0]
    else:
        B, Bmid, x0, other = Om, Omid, vec_o, E
        second = ev_e[0] if (len(ev_o) < 2 or ev_e[0] < ev_o[1]) else ev_o[1]
        lowest = ev_o[0]
    x, xx, mu, r, steps = _polish(B, Bmid, x0)
    sigma = arb(((lowest + second) / 2).mid())
    if not (mu + r < sigma):
        raise ValueError("residual too large to separate the lowest eigenvalue")
    kappa = arb((1 + 2 * abs(sigma - mu)).mid())
    if not ccm._positive_definite(_shifted_rows(B, sigma, x, xx, kappa)):
        raise ValueError("could not certify a single eigenvalue below sigma "
                         "in the %s block" % ("even" if even_lowest else "odd"))
    if not ccm._positive_definite(_shifted_rows(other, sigma)):
        raise ValueError("could not certify that the %s block is above sigma"
                         % ("odd" if even_lowest else "even"))
    eps = mu + arb(0, r)
    sqrt2 = arb(2).sqrt()
    out = {"parity": "even" if even_lowest else "odd",
           "even_simple": even_lowest, "eps": eps, "sigma": sigma,
           "residual": r, "rqi_steps": steps,
           "approx_even": ev_e[:n_report], "approx_odd": ev_o[:n_report],
           "n_negative_even": sum(1 for t in ev_e if t < 0),
           "n_negative_odd": sum(1 for t in ev_o if t < 0),
           "max_even": ev_e[-1], "max_odd": ev_o[-1]}
    if even_lowest:
        s = sqrt2 * r / (sigma - mu - r)
        if not (s < 1):
            raise ValueError("eigenvector enclosure too wide")
        rad = arb(0, s.abs_upper())
        norm = xx.sqrt()
        v = [x[i, 0] / norm + rad for i in range(N + 1)]
        certified = True
    else:
        # lowest even eigenvector, approximate only (CCM's construction is
        # not defined when the ground state is odd)
        xe, xxe, mue, re_, _ = _polish(E, Emid, vec_e)
        norm = xxe.sqrt()
        v = [arb((xe[i, 0] / norm).mid()) for i in range(N + 1)]
        certified = False
        out["lowest_even"] = mue + arb(0, re_)
    tot = v[0] + sqrt2 * sum(v[1:], arb(0))
    if tot.contains(0):
        raise ValueError("normalisation sum_j xi_j not separated from 0")
    out["xi"] = [v[0] / tot] + [c / (sqrt2 * tot) for c in v[1:]]
    out["xi_certified"] = certified
    return out


def inertia_below(M, sigma):
    """Number of eigenvalues of the symmetric ball matrix M below sigma, by
    LDL^T without pivoting in ball arithmetic (Sylvester's law of inertia:
    it is the number of negative pivots).  Returns None if some pivot ball
    contains 0 (no conclusion at this precision)."""
    rows = _shifted_rows(M, sigma)
    n = len(rows)
    neg = 0
    for j in range(n):
        rj = rows[j]
        piv = rj[j]
        if piv > 0:
            pass
        elif piv < 0:
            neg += 1
        else:
            return None
        inv = 1 / piv
        for i in range(j + 1, n):
            f = rj[i] * inv
            ri = rows[i]
            for k in range(i, n):
                ri[k] = ri[k] - f * rj[k]
    return neg


def smallest_positive_even(tab):
    """The smallest positive eigenvalue of the even block and its eigenvector
    (used when the form has negative eigenvalues, so that the ground state is
    not the eigenvector with the tiny eigenvalue).

    Approximate spectrum -> index i of the smallest positive eigenvalue ->
    Rayleigh-quotient polish, rigorous residual r.  Inertia counts at 0, at
    sigma_lo = (that eigenvalue)/2 and at sigma_hi = midpoint to the next one
    certify (when they succeed) that the even block has exactly i negative
    eigenvalues, none in [0, sigma_lo], and exactly one in (sigma_lo,
    sigma_hi): it lies in [mu - r, mu + r], and the eigenvector enclosure
    follows from the Davis-Kahan bound with that gap.

    Returns a dict (keys: index, mu, residual, certified, n_negative_even,
    n_negative_odd (certified counts or None), xi (enclosure if certified,
    else approximate), xi_certified).  Raises ValueError if there is no
    positive eigenvalue or the residual does not separate it."""
    N = tab["N"]
    E, Om = ccm.parity_blocks(None, N, tab)
    Emid = _mid_mat(E)

    def pick(vals):
        for i, v in enumerate(vals):
            if v > 0:
                return i
        return None

    ev, x0 = _approx_spectrum(Emid, vectors=True, index=pick)
    if x0 is None:
        raise ValueError("no positive even eigenvalue")
    i = pick(ev)
    x, xx, mu, r, steps = _polish(E, Emid, x0)
    sigma_lo = arb((ev[i] / 2).mid())
    if i + 1 < len(ev):
        sigma_hi = arb(((ev[i] + ev[i + 1]) / 2).mid())
    else:
        sigma_hi = arb((2 * ev[i]).mid())
    if not (mu - r > sigma_lo and mu + r < sigma_hi):
        raise ValueError("residual too large to separate the smallest positive eigenvalue")
    c0 = inertia_below(E, arb(0))
    clo = inertia_below(E, sigma_lo)
    chi = inertia_below(E, sigma_hi)
    co = inertia_below(Om, arb(0))
    certified = (c0 == i and clo == i and chi == i + 1)
    sqrt2 = arb(2).sqrt()
    norm = xx.sqrt()
    if certified:
        gap_lo = mu - r - sigma_lo
        gap_hi = sigma_hi - mu - r
        gap = gap_lo if gap_lo < gap_hi else gap_hi
        s = sqrt2 * r / gap
        if not (s < 1):
            raise ValueError("eigenvector enclosure too wide")
        rad = arb(0, s.abs_upper())
        v = [x[j, 0] / norm + rad for j in range(N + 1)]
    else:
        v = [arb((x[j, 0] / norm).mid()) for j in range(N + 1)]
    tot = v[0] + sqrt2 * sum(v[1:], arb(0))
    if tot.contains(0):
        raise ValueError("normalisation sum_j xi_j not separated from 0")
    xi = [v[0] / tot] + [c / (sqrt2 * tot) for c in v[1:]]
    return {"index": i, "mu": mu + arb(0, r), "residual": r, "certified": bool(certified),
            "n_negative_even": c0, "n_negative_odd": co,
            "inertia_counts": [c0, clo, chi],
            "sigma_lo": sigma_lo, "sigma_hi": sigma_hi,
            "approx_even": ev[:max(6, i + 3)], "xi": xi, "xi_certified": bool(certified),
            "L": tab["L"]}


def certified_complex_zeros(xi, L, start_prec: int = 768):
    """All zeros z (Re z >= 0) of S(z) = sum_j xi_j/(z - 2 pi j/L) for an even
    real xi with sum_j xi_j = 1, real or not, each certified.

    With w = z^2: g(w) = 1 + sum_n c_n/(w - p_n) has exactly N zeros in the
    complex plane.  Approximate eigenvalues of diag(p) - c 1^T are polished by
    Newton iteration; for each, an interval Newton step on a disc W proves
    that g has exactly one zero in W.  A disc centred on the real axis then
    contains a real zero (g has real coefficients).  N pairwise disjoint
    discs account for all zeros.

    Returns (zeros, info): zeros = list of acb (z = sqrt(w), Re z >= 0) sorted
    by real part; info = {"n_nonreal", "start_prec_bits"}.  Raises ValueError
    if the N zeros cannot all be certified."""
    N = len(xi) - 1
    d = 2 * arb.pi() / L
    p = [(d * n) ** 2 for n in range(1, N + 1)]
    c = [2 * xi[n] * p[n - 1] for n in range(1, N + 1)]

    def g_and_dg(wv):
        gv = acb(1)
        dg = acb(0)
        for cn, pn in zip(c, p):
            t = 1 / (wv - pn)
            gv = gv + cn * t
            dg = dg - cn * t * t
        return gv, dg

    def certify(starts):
        ws = []
        tiny = arb(2) ** (-(ctx.prec - 24))
        for w0 in starts:
            w0 = acb(w0.real.mid(), w0.imag.mid())
            for _ in range(100):
                gv, dg = g_and_dg(w0)
                step = gv / dg
                if not step.is_finite():
                    return None
                w0 = w0 - step
                w0 = acb(w0.real.mid(), w0.imag.mid())
                sm = abs(acb(step.real.mid(), step.imag.mid()))
                srad = arb(max(float(step.real.rad()), float(step.imag.rad())))
                if sm < abs(w0) * tiny or not (sm > srad):
                    break
            # a zero within the noise of the real axis is re-centred on it
            if abs(w0.imag) < abs(w0) * arb(2) ** (-(ctx.prec // 2)):
                w0 = acb(w0.real.mid(), 0)
            gv, dg = g_and_dg(w0)
            if not (gv.is_finite() and dg.is_finite()) or dg.contains(0):
                return None
            r = (gv / dg).abs_upper() * 4 \
                + abs(w0).abs_upper() * arb(2) ** (-(ctx.prec - 16))
            Nw = None
            for _ in range(60):
                rr = arb(0, r)
                W = acb(w0.real + rr, w0.imag + rr)
                _, dW = g_and_dg(W)
                if dW.is_finite() and not dW.contains(0):
                    cand = w0 - gv / dW
                    if W.contains_interior(cand):
                        Nw = cand
                        break
                r = r * 16
            if Nw is None:
                return None
            if w0.imag.is_zero():
                Nw = acb(Nw.real, 0)        # the unique zero in a symmetric box is real
            ws.append(Nw)
        for i in range(len(ws)):
            for j in range(i + 1, len(ws)):
                if ws[i].overlaps(ws[j]):
                    return None
        return ws

    full = ctx.prec
    qr_prec = min(full, start_prec)
    while True:
        with ccm.working_precision(qr_prec):
            M = acb_mat([[(p[i].mid() if i == j else 0) - c[i].mid()
                          for j in range(N)] for i in range(N)])
            approx = M.eig(algorithm="approx")
        ws = certify(approx)
        if ws is not None:
            break
        if qr_prec >= full:
            raise ValueError("could not isolate and certify all %d zeros" % N)
        qr_prec = min(full, 2 * qr_prec)
    zs = []
    nonreal = 0
    for wv in ws:
        if wv.imag.is_zero():
            if wv.real > 0:
                z = acb(wv.real.sqrt())
            elif wv.real < 0:
                z = acb(0, (-wv.real).sqrt())
                nonreal += 1
            else:
                raise ValueError("zero of g not separated from w = 0")
        else:
            z = wv.sqrt()
            if z.real < 0:
                z = -z
            nonreal += 1
        zs.append(z)
    zs.sort(key=lambda t: (float(t.real.mid()), float(t.imag.mid())))
    return zs, {"n_nonreal": nonreal, "start_prec_bits": qr_prec}


# --------------------------------------------------------------------------
# zeros of the Fourier transform of xi
# --------------------------------------------------------------------------
def zeros_general(xi, L, certified_input: bool = True):
    """Zeros of S(z) = sum_j xi_j/(z - 2 pi j/L) in the right half plane.

    First tries `zv.ccm.ccm_zeros` (all N zeros real, positive, each certified
    by interval Newton).  If that fails (possible only when xi is not an
    even-simple ground state, or at insufficient precision) falls back to the
    approximate complex eigenvalues of diag(p) - c 1^T polished by Newton
    (non-rigorous).

    Returns (zeros, info); zeros is a list of acb sorted by real part; info
    has "certified" (bool) and "n_nonreal" (zeros with |Im| > 1e-20 |z|)."""
    if certified_input:
        try:
            zs, info = ccm.ccm_zeros(xi, L)
            return [acb(z) for z in zs], {"certified": True, "n_nonreal": 0,
                                         "start_prec_bits": info["start_prec_bits"]}
        except (ValueError, ZeroDivisionError):
            pass
    N = len(xi) - 1
    d = 2 * arb.pi() / L
    p = [arb(((d * n) ** 2).mid()) for n in range(1, N + 1)]
    c = [arb((2 * xi[n] * p[n - 1]).mid()) for n in range(1, N + 1)]
    M = acb_mat([[(p[i] if i == j else 0) - c[i] for j in range(N)]
                 for i in range(N)])
    approx = M.eig(algorithm="approx")

    def g_and_dg(wv):
        gv = acb(1)
        dg = acb(0)
        for cn, pn in zip(c, p):
            t = 1 / (wv - pn)
            gv = gv + cn * t
            dg = dg - cn * t * t
        return gv, dg

    out = []
    for w0 in approx:
        wv = acb(w0.real.mid(), w0.imag.mid())
        for _ in range(60):
            gv, dg = g_and_dg(wv)
            step = gv / dg
            if not step.is_finite():
                break
            wv = wv - step
            wv = acb(wv.real.mid(), wv.imag.mid())
            if abs(step).abs_upper() < abs(wv).abs_lower() * arb(2) ** (-(ctx.prec - 40)):
                break
        z = wv.sqrt()
        if z.real < 0:
            z = -z
        out.append(acb(z.real.mid(), z.imag.mid()))
    out.sort(key=lambda t: float(t.real.mid()))
    nonreal = sum(1 for z in out
                  if abs(float(z.imag.mid())) > 1e-20 * max(1.0, abs(float(z.real.mid()))))
    return out, {"certified": False, "n_nonreal": nonreal, "start_prec_bits": ctx.prec}


# --------------------------------------------------------------------------
# one run
# --------------------------------------------------------------------------
def run_general(spec: LSpec, cutoff, N: int, prec: int):
    """Matrix, certified ground state and zeros of xihat at one precision."""
    with ccm.working_precision(prec):
        tab = general_tables(spec, cutoff, N)
        gs = ground_state_general(tab)
        zeros, zinfo = zeros_general(gs["xi"], tab["L"], gs["xi_certified"])
        if gs["xi_certified"] and not zinfo["certified"]:
            raise ValueError("zeros of xihat not certified at this precision")
        out = dict(gs)
        out.update({"spec": spec.name, "cutoff": str(ccm._as_fraction(cutoff)),
                    "N": N, "prec_bits": prec, "L": tab["L"],
                    "weights": tab["weights"],
                    "series_terms": tab["series_terms"],
                    "series_tail_bound": tab["series_tail_bound"],
                    "zeros": zeros, "zeros_info": zinfo})
        return out


def run_general_adaptive(spec: LSpec, cutoff, N: int, prec: int = 256,
                         max_prec: int = 16384, min_bits: int = 40):
    """`run_general` with the precision doubled until the certificate
    succeeds, the lowest eigenvalue has at least `min_bits` relative bits
    and (when certified) every zero has radius below 2^-min_bits relative
    to the distance resolution needed by the caller (checked by the caller
    through `needs_more`)."""
    attempts = []
    while True:
        try:
            res = run_general(spec, cutoff, N, prec)
        except (ValueError, ZeroDivisionError) as exc:
            attempts.append((prec, "failed: " + str(exc)))
        else:
            with ccm.working_precision(prec):
                eps = res["eps"]
                ok = bool(eps.rad() < abs(eps.mid()) * arb(2) ** (-min_bits))
            if ok:
                attempts.append((prec, "ok"))
                return res, attempts
            attempts.append((prec, "eigenvalue radius too large"))
        if prec >= max_prec:
            raise ValueError("no certified result up to %d bits: %r"
                             % (max_prec, attempts))
        prec *= 2


# --------------------------------------------------------------------------
# L-functions with periodic coefficients: values, zeros
# --------------------------------------------------------------------------
def periodic_L(values, s):
    """L(s) = sum_n a(n) n^-s for a(n) periodic with period P = len(values):
    P^-s sum_r a(r) zeta(s, r/P) (Hurwitz zeta, analytic continuation)."""
    P = len(values)
    s = acb(s)
    tot = acb(0)
    for r, v in enumerate(values, 1):
        if not (v == 0):
            tot = tot + v * s.zeta(arb(r) / P)
    return acb(P) ** (-s) * tot


def completed_L(spec: LSpec, s):
    """Lambda(s) = (q/pi)^(s/2) Gamma((s+a)/2) L(s)."""
    s = acb(s)
    g = (acb(spec.conductor) / acb.pi()) ** (s / 2) * ((s + spec.parity) / 2).gamma()
    return g * periodic_L(spec.values(), s)


def hardy_real(spec: LSpec, t):
    """Z(t) = e^{i theta(t)} L(1/2 + it) with
    theta = Im lgamma((1/2 + a + it)/2) + (t/2) log(q/pi): equals
    Lambda(1/2+it)/|gamma factor|, real when the root number is +1.
    Returns the acb value (imaginary part should vanish)."""
    t = arb(t)
    s = acb(arb(1) / 2, t)
    th = ((s + spec.parity) / 2).lgamma().imag + t / 2 * (arb(spec.conductor) / arb.pi()).log()
    return acb(0, th).exp() * periodic_L(spec.values(), s)


def online_zeros(spec: LSpec, t1: float, t2: float, step: float = 0.02,
                 prec: int = 96):
    """Approximate zeros of Z on (t1, t2] from sign changes on a grid,
    refined by bisection to about 1e-14 (floats).  Close pairs may be
    missed: check the count with `count_zeros`."""
    out = []
    with ccm.working_precision(prec):
        def z(t):
            return float(hardy_real(spec, t).real.mid())
        n = max(1, int(round((t2 - t1) / step)))
        ts = [t1 + (t2 - t1) * i / n for i in range(n + 1)]
        prev = z(ts[0])
        for i in range(1, n + 1):
            cur = z(ts[i])
            if prev == 0.0:
                prev = cur
                continue
            if cur == 0.0 or (prev < 0) != (cur < 0):
                a, b, fa = ts[i - 1], ts[i], prev
                for _ in range(48):
                    m = 0.5 * (a + b)
                    fm = z(m)
                    if (fm < 0) == (fa < 0):
                        a, fa = m, fm
                    else:
                        b = m
                out.append(0.5 * (a + b))
            prev = cur
    return out


def refine_online_zero(spec: LSpec, t0: float, prec: int):
    """Zero of Z near t0 to the precision `prec` (bits), as a certified ball:
    Newton iteration with a difference quotient, at doubling precision, then a
    sign change of Z certified in ball arithmetic at t -/+ delta."""
    t = arb(t0)
    p = 128
    while True:
        p = min(p, prec + 40)
        with ccm.working_precision(p):
            for _ in range(3):
                h = arb(2) ** (-(p // 3))
                f0 = hardy_real(spec, t).real
                f1 = hardy_real(spec, t + h).real
                f_1 = hardy_real(spec, t - h).real
                d = (f1 - f_1) / (2 * h)
                t = arb((t - f0 / d).mid())
        if p >= prec + 40:
            break
        p *= 2
    with ccm.working_precision(prec + 40):
        delta = arb(2) ** (-prec)
        for _ in range(40):
            lo = hardy_real(spec, t - delta).real
            hi = hardy_real(spec, t + delta).real
            if (lo < 0 and hi > 0) or (lo > 0 and hi < 0):
                return t + arb(0, delta)
            delta = delta * 16
    raise ValueError("could not certify the zero near %r" % t0)


def count_zeros(spec: LSpec, t1: float, t2: float, left: float = -1.2,
                right: float = 2.2, prec: int = 96, max_step: float = 0.05):
    """Number of zeros of Lambda in the rectangle [left, right] x [t1, t2] by
    the argument principle: the change of arg Lambda around the boundary is
    accumulated with adaptive step so that consecutive values differ in
    argument by less than 0.5 rad.  Numerical, not a proof."""
    import math
    corners = [(left, t1), (right, t1), (right, t2), (left, t2), (left, t1)]
    total = 0.0
    with ccm.working_precision(prec):
        def val(x, y):
            return completed_L(spec, acb(x, y))

        for (x0, y0), (x1, y1) in zip(corners, corners[1:]):
            length = math.hypot(x1 - x0, y1 - y0)
            u = 0.0
            cur = val(x0, y0)
            step = min(max_step, length) / length
            while u < 1.0:
                un = min(1.0, u + step)
                nxt = val(x0 + (x1 - x0) * un, y0 + (y1 - y0) * un)
                ratio = nxt / cur
                if not ratio.is_finite():
                    raise ValueError("zero on the contour")
                da = float(ratio.arg().mid())
                if abs(da) > 0.5 and (un - u) * length > 1e-9:
                    step = step / 2
                    continue
                total += da
                u, cur = un, nxt
                step = min(step * 1.5, max_step / length)
    return total / (2 * math.pi)


def offline_zeros(spec: LSpec, t1: float, t2: float, sigma_min: float = 0.5,
                  sigma_max: float = 2.0, grid: float = 0.1, prec: int = 128,
                  tol: float = 1e-6):
    """Zeros rho of L with Re rho > 1/2 + tol and t1 < Im rho <= t2, by Newton
    iteration (difference-quotient derivative) from a grid of starting
    points.  Returns a list of (re, im) floats.  Non-rigorous; completeness is
    checked by the caller against `count_zeros`."""
    found = []
    with ccm.working_precision(prec):
        vals = spec.values()
        h = arb(2) ** (-(prec // 3))

        def f(s):
            return periodic_L(vals, s)

        ns = int(round((sigma_max - sigma_min) / grid)) + 1
        nt = int(round((t2 - t1) / grid)) + 1
        for i in range(ns):
            for j in range(nt):
                s = acb(sigma_min + i * grid, t1 + j * grid)
                ok = False
                for _ in range(40):
                    f0 = f(s)
                    d = (f(s + h) - f(s - h)) / (2 * h)
                    if not d.is_finite() or d.contains(0):
                        break
                    step = f0 / d
                    s = s - step
                    s = acb(s.real.mid(), s.imag.mid())
                    re, im = float(s.real.mid()), float(s.imag.mid())
                    if not (-1.5 < re < 3.0 and t1 - 2 < im < t2 + 2):
                        break
                    if abs(step).abs_upper() < 1e-25:
                        ok = True
                        break
                if not ok:
                    continue
                re, im = float(s.real.mid()), float(s.imag.mid())
                if re < 0.5 - tol:
                    re = 1.0 - re           # mirror zero 1 - conj(rho)
                if re > 0.5 + tol and t1 < im <= t2:
                    if not any(abs(re - a) < 1e-8 and abs(im - b) < 1e-8
                               for a, b in found):
                        found.append((re, im))
    return sorted(found, key=lambda t: t[1])


def refine_offline_zero(spec: LSpec, re: float, im: float, prec: int):
    """Zero of L off the critical line near re + i im, by Newton iteration with
    a difference quotient at increasing precision.  NOT certified: returns
    (rho as acb midpoint, |L(rho)| upper bound, last Newton step upper bound)."""
    s = acb(re, im)
    p = 128
    step = None
    while True:
        p = min(p, prec + 40)
        with ccm.working_precision(p):
            vals = spec.values()
            h = arb(2) ** (-(p // 3))
            for _ in range(4):
                f0 = periodic_L(vals, s)
                d = (periodic_L(vals, s + h) - periodic_L(vals, s - h)) / (2 * h)
                step = f0 / d
                s = s - step
                s = acb(s.real.mid(), s.imag.mid())
        if p >= prec + 40:
            break
        p *= 2
    with ccm.working_precision(prec + 40):
        resid = float(abs(periodic_L(spec.values(), s)).abs_upper())
        return s, resid, float(abs(step).abs_upper())


# --------------------------------------------------------------------------
# independent checks of the archimedean term
# --------------------------------------------------------------------------
def arch_quad_general(spec: LSpec, cutoff, n: int, m: int, dps: int = 40):
    """W_R^{(q,a)}(V_n, V_m) by tanh-sinh quadrature (mpmath) of the x-space
    definition given in the module docstring, with omega = q(U_n,U_m):

      (omega(0)/2) (gamma_E + log(pi/q) + log(1 - e^{-2L}))
        + int_0^L [omega(x) e^{(1/2-a)x} - omega(0) e^{-x}]/(e^x - e^{-x}) dx

    (the last log is -omega(0) int_L^inf e^{-x}/(e^x - e^{-x}) dx)."""
    import mpmath as mp
    c = ccm._as_fraction(cutoff)
    a = spec.parity
    with mp.workdps(dps + 30):
        L = mp.log(mp.mpf(c.numerator) / c.denominator)
        am, an = 2 * mp.pi * m / L, 2 * mp.pi * n / L
        e = mp.mpf(1) / 2 - a
        if n != m:
            def f(x):
                if x == 0:
                    return -1 / L
                om = 2 * mp.cos((am + an) * x / 2) * mp.sin((am - an) * x / 2) \
                    / (mp.pi * (n - m))
                return om * mp.exp(e * x) / (2 * mp.sinh(x))
            pts = mp.linspace(0, L, 2 * max(abs(n), abs(m)) + 3)
            return mp.quad(f, pts)

        def f(x):
            if x == 0:
                return (mp.mpf(3) / 2 - a) - 1 / L
            om2 = -(2 * x / L) * mp.cos(an * x) - 4 * mp.sin(an * x / 2) ** 2   # omega - 2
            num = om2 * mp.exp(e * x) + 2 * mp.exp(-x) * mp.expm1((e + 1) * x)
            return num / (2 * mp.sinh(x))
        pts = mp.linspace(0, L, 2 * abs(n) + 3)
        integral = mp.quad(f, pts)
        return integral + mp.euler + mp.log(mp.pi / spec.conductor) \
            + mp.log(1 - mp.exp(-2 * L))


def arch_fourier_check(parity: int, conductor: int, width=1, dps: int = 30):
    """Check of the x-space formula for W_R^{(q,a)} against its Fourier-side
    definition for the Gaussian G(x) = exp(-x^2/width^2):

      lhs = -(1/2pi) int Ghat(t) [log(q/pi) + Re psi((1/2+a)/2 + it/2)] dt
      rhs = (gamma_E + log(pi/q)) G(0)
            + int_0^inf [2 G(x) e^{(1/2-a)x} - 2 G(0) e^{-x}]/(e^x - e^{-x}) dx

    Returns (lhs, rhs) as mpmath numbers."""
    import mpmath as mp
    a = parity
    with mp.workdps(dps + 15):
        wd = mp.mpf(width)
        s2 = (mp.mpf(1) / 2 + a) / 2

        def ghat(t):                       # int exp(-x^2/w^2) e^{-itx} dx
            return wd * mp.sqrt(mp.pi) * mp.exp(-(wd * t) ** 2 / 4)

        T = 2 * mp.sqrt((dps + 20) * mp.log(10)) / wd
        lhs = -mp.quad(lambda t: ghat(t) * (mp.log(mp.mpf(conductor) / mp.pi)
                                            + mp.re(mp.digamma(mp.mpc(s2, t / 2)))),
                       mp.linspace(-T, T, 41)) / (2 * mp.pi)

        def f(x):
            if x == 0:
                return (mp.mpf(3) / 2 - a)
            g = mp.exp(-(x / wd) ** 2)
            # 2 g e^{ex} - 2 e^{-x} = 2 (g - 1) e^{ex} + 2 e^{-x} expm1((e+1)x)
            e = mp.mpf(1) / 2 - a
            num = 2 * mp.expm1(-(x / wd) ** 2) * mp.exp(e * x) \
                + 2 * mp.exp(-x) * mp.expm1((e + 1) * x)
            return num / (2 * mp.sinh(x))
        X = wd * mp.sqrt((dps + 20) * mp.log(10)) + 5
        rhs = mp.quad(f, mp.linspace(0, X, 21)) \
            + mp.quad(lambda x: -2 * mp.exp(-x) / (2 * mp.sinh(x)), [X, 2 * X, mp.inf]) \
            + mp.euler + mp.log(mp.pi / mp.mpf(conductor))
        return lhs, rhs
