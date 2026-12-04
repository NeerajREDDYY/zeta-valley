"""One-parameter families between a genuine Dirichlet L-function and a "fake"
one with the same functional equation (Experiment 14).

Construction (prime modulus q, primitive root g0, characters
chi_k(g0^j) = exp(2 pi i j k/(q-1)), parity a_k = k mod 2):

    real character      chi_R = chi_{(q-1)/2}      (Legendre symbol)
    complex pair        chi_k, conj chi_k = chi_{q-1-k},  k = (q-1)/2 mod 2

Functional equation of a primitive character of parity a:

    Lambda(s, chi) = (q/pi)^(s/2) Gamma((s+a)/2) L(s, chi)
    Lambda(s, chi) = W(chi) Lambda(1-s, conj chi),   W(chi) = tau(chi)/(i^a sqrt q)

so with e^(2 i phi) = conj W(chi_k) the real-coefficient function

    g(s) = [e^(i phi) L(s, chi_k) + e^(-i phi) L(s, conj chi_k)] / (2 cos phi)
         = sum_n b(n) n^-s,    b(n) = Re chi_k(n) - tan(phi) Im chi_k(n)

has Lambda_g(s) = Lambda_g(1-s), the functional equation of L(s, chi_R)
(W(chi_R) = 1).  The family is

    f_t(s) = [L(s, chi_R) + t g(s)] / (1 + t),      t = tan(theta),

coefficients a_t(n) = (chi_R(n) + t b(n))/(1 + t), a_t(1) = 1; t = 0 is the
L-function, t = "inf" is g (the analogue of the Davenport-Heilbronn function).
Nothing here is taken on trust: experiments/exp14_construct.py verifies the
root number, the functional equation and the coefficients in ball arithmetic.

The module also has a cheap certified sign test of the Weil-form matrix
(inertia of both parity blocks at 0 by LDL^T in ball arithmetic) used for
the bisection of the critical cut-off.
"""
from __future__ import annotations

from fractions import Fraction

from flint import acb, arb, arb_mat, ctx

from . import ccm
from . import ccm_general as cg

__all__ = [
    "primitive_root", "character_values", "gauss_sum", "root_number",
    "family_base", "family_values", "family_spec", "tkey", "parse_t",
    "theta_of", "inertia_at_zero", "sign_test", "hardy_pair", "hurwitz_row",
    "near_zero_eigen", "parity_vectors", "moved_pair_blocks", "bisect_threshold",
]


# --------------------------------------------------------------------------
# characters
# --------------------------------------------------------------------------
def primitive_root(q: int) -> int:
    for g in range(2, q):
        x, seen = 1, set()
        for _ in range(q - 1):
            x = x * g % q
            seen.add(x)
        if len(seen) == q - 1:
            return g
    raise ValueError("no primitive root (q must be an odd prime)")


def _dlog(q: int):
    g = primitive_root(q)
    idx, x = {}, 1
    for j in range(q - 1):
        idx[x] = j
        x = x * g % q
    return idx


def character_values(q: int, k: int):
    """chi_k(1..q) as acb (chi_k(q) = 0), chi_k(g0^j) = exp(2 pi i j k/(q-1))."""
    idx = _dlog(q)
    out = []
    for n in range(1, q):
        out.append(acb(0, 2 * arb.pi() * (idx[n] * k % (q - 1)) / (q - 1)).exp())
    out.append(acb(0))
    return out


def real_character_values(q: int):
    """Legendre symbol mod q as integers (exact)."""
    idx = _dlog(q)
    return [(1 if idx[n] % 2 == 0 else -1) for n in range(1, q)] + [0]


def gauss_sum(vals):
    q = len(vals)
    tot = acb(0)
    for n, v in enumerate(vals, 1):
        if n < q:
            tot = tot + v * acb(0, 2 * arb.pi() * n / q).exp()
    return tot


def root_number(q: int, k: int):
    a = k % 2
    tau = gauss_sum(character_values(q, k))
    return tau / (acb(0, 1) ** a * arb(q).sqrt())


def family_base(q: int, k: int):
    """Data of the family (current precision): parity, chi_R (ints), the
    complex character, its root number W, phi = -arg(W)/2, tan(phi), and the
    coefficients b(1..q) of g."""
    kr = (q - 1) // 2
    if (k - kr) % 2 or k % (q - 1) in (0, kr):
        raise ValueError("chi_k must be complex with the parity of the real character")
    a = kr % 2
    chi = character_values(q, k)
    W = root_number(q, k)
    phi = -W.arg() / 2
    tanphi = phi.tan()
    b = [chi[n].real - tanphi * chi[n].imag for n in range(q)]
    b[q - 1] = arb(0)
    b[0] = arb(1)
    return {"q": q, "k": k, "parity": a, "chi_real": real_character_values(q),
            "chi": chi, "W": W, "phi": phi, "tan_phi": tanphi, "b": b}


# --------------------------------------------------------------------------
# the family
# --------------------------------------------------------------------------
def parse_t(t):
    """t = tan(theta): 'inf' or an exact rational (Fraction / int / str)."""
    if isinstance(t, str) and t.strip().lower() == "inf":
        return "inf"
    return Fraction(t)


def tkey(t) -> str:
    t = parse_t(t)
    if t == "inf":
        return "inf"
    s = "%d_%d" % (t.numerator, t.denominator) if t.denominator != 1 else "%d" % t.numerator
    return s.replace("-", "m")


def theta_of(t) -> float:
    import math
    t = parse_t(t)
    return math.pi / 2 if t == "inf" else math.atan(float(t))


def family_values(q: int, k: int, t):
    """One period a_t(1..q) of the coefficients of f_t (arb, current precision)."""
    t = parse_t(t)
    base = family_base(q, k)
    if t == "inf":
        return list(base["b"])
    if t == -1:
        raise ValueError("t = -1: first coefficient vanishes")
    ta = arb(t.numerator) / t.denominator
    return [(arb(r) + ta * b) / (1 + ta) for r, b in zip(base["chi_real"], base["b"])]


def family_spec(q: int, k: int, t) -> cg.LSpec:
    t = parse_t(t)
    kr = (q - 1) // 2
    a = kr % 2
    name = "fam%d_%d_t%s" % (q, k, tkey(t))
    if t != "inf" and t == 0:
        chi = real_character_values(q)
        spec = cg.character_spec(name, chi, a, q)
        return spec

    cache = {}

    def values():
        # one period of coefficients, memoised per working precision
        p = ctx.prec
        if p not in cache:
            cache[p] = family_values(q, k, t)
        return list(cache[p])

    def weights(cutoff):
        vals = values()
        nmax = int(ccm._as_fraction(cutoff))
        c = cg.log_derivative_coeffs(lambda n: vals[(n - 1) % q], nmax)
        return [(n, c[n]) for n in range(2, nmax + 1)]

    return cg.LSpec(name, a, q, 0, weights, values=values,
                    description="f_t = (L(chi_R) + t g)/(1+t), q=%d, pair k=%d, t=%s"
                                % (q, k, t))


# --------------------------------------------------------------------------
# Hardy functions of L(chi_R) and g on a common Hurwitz evaluation
# --------------------------------------------------------------------------
def hurwitz_row(q: int, s):
    """q^-s zeta(s, r/q), r = 1..q-1 (list of acb)."""
    s = acb(s)
    pre = acb(q) ** (-s)
    return [pre * s.zeta(arb(r) / q) for r in range(1, q)]


def hardy_pair(q: int, k: int, t, base=None):
    """(Z_R(t), Z_g(t)): the real Hardy functions of L(s, chi_R) and g at
    height t, Z = e^{i vartheta(t)} L(1/2 + it),
    vartheta = Im lgamma((1/2 + a + it)/2) + (t/2) log(q/pi).
    The Hardy function of f_tau is (Z_R + tau Z_g)/(1 + tau).
    Returns two acb (imaginary parts should vanish)."""
    base = base if base is not None else family_base(q, k)
    a = base["parity"]
    t = arb(t)
    s = acb(arb(1) / 2, t)
    hz = hurwitz_row(q, s)
    th = ((s + a) / 2).lgamma().imag + t / 2 * (arb(q) / arb.pi()).log()
    ph = acb(0, th).exp()
    LR = sum((hz[r] * base["chi_real"][r] for r in range(q - 1)), acb(0))
    Lg = sum((hz[r] * base["b"][r] for r in range(q - 1)), acb(0))
    return ph * LR, ph * Lg


# --------------------------------------------------------------------------
# certified sign test of the Weil-form matrix
# --------------------------------------------------------------------------
def inertia_at_zero(spec: cg.LSpec, cutoff, N: int, prec: int):
    """Certified numbers (n_even, n_odd) of negative eigenvalues of the two
    parity blocks at precision `prec`; an entry is None when a pivot ball of
    the LDL^T factorisation contains 0 (no conclusion at this precision)."""
    with ccm.working_precision(prec):
        tab = cg.general_tables(spec, cutoff, N)
        E, Om = ccm.parity_blocks(None, N, tab)
        ne = cg.inertia_below(E, arb(0))
        no = cg.inertia_below(Om, arb(0))
    return ne, no


def sign_test(spec: cg.LSpec, cutoff, N: int, prec: int = 256, max_prec: int = 16384):
    """Certified inertia at 0, the precision being doubled until both counts
    are decided.  Returns {"neg_even", "neg_odd", "prec_bits", "attempts"}.
    neg_even + neg_odd == 0 certifies that the matrix is positive definite;
    > 0 certifies a negative eigenvalue (for this N and hence for all larger N).
    Raises ValueError if undecided at max_prec."""
    attempts = []
    while True:
        ne, no = inertia_at_zero(spec, cutoff, N, prec)
        attempts.append([prec, ne, no])
        if ne is not None and no is not None:
            return {"neg_even": ne, "neg_odd": no, "prec_bits": prec, "attempts": attempts}
        if prec >= max_prec:
            raise ValueError("inertia undecided up to %d bits: %r" % (max_prec, attempts))
        prec *= 2


# --------------------------------------------------------------------------
# eigenvalue closest to zero of one block (inverse iteration + certificate)
# --------------------------------------------------------------------------
def near_zero_eigen(M, steps: int = 6, shift=None):
    """Eigenvalue of the symmetric ball matrix M closest to `shift` (default 0)
    by inverse iteration with approximate solves, then a rigorous Rayleigh
    quotient mu and residual r: some eigenvalue of M lies in [mu - r, mu + r]
    (certified).  That it is the one closest to the shift is NOT certified
    here (use inertia counts).  Returns (mu, r, x) with x the exact vector."""
    n = M.nrows()
    Mmid = cg._mid_mat(M)
    if shift is not None:
        Mmid = arb_mat([[Mmid[i, j] - (shift if i == j else 0) for j in range(n)]
                        for i in range(n)])
    x = arb_mat(n, 1, [arb(1) / (1 + i) for i in range(n)])
    for _ in range(steps):
        try:
            y = Mmid.solve(x, algorithm="approx")
        except ZeroDivisionError:
            break
        if not all(y[i, 0].is_finite() for i in range(n)):
            break
        x = cg._normalised_mid(y)
    xx, mu, r = cg._rayleigh(M, x)
    return mu, r, x


# --------------------------------------------------------------------------
# "designed fake": the zero side of the form with two zeros moved off the line
# --------------------------------------------------------------------------
def parity_vectors(L, N: int, g):
    """Evaluation vectors of the parity bases at the (complex) frequency g:
    e_n(g) = (Vhat_n(g) + Vhat_{-n}(g))/sqrt2 (e_0 = Vhat_0), n = 0..N, and
    o_n(g) = (Vhat_n(g) - Vhat_{-n}(g))/sqrt2, n = 1..N, with
    Vhat_n(s) = 2 L^(-1/2) sin(s L/2)/(s - 2 pi n/L)
    (the convention in which tau[n, m] = sum over zeros of Vhat_n(g) Vhat_m(g),
    results/exp4/NOTES.md section 2.3).  Returns two lists of acb."""
    g = acb(g)
    pref = 2 * (g * L / 2).sin() / acb(L).sqrt()
    sqrt2 = arb(2).sqrt()
    g2 = g * g
    ev = [pref / g]
    od = []
    for n in range(1, N + 1):
        w = 2 * arb.pi() * n / L
        den = g2 - w * w
        ev.append(pref * sqrt2 * g / den)
        od.append(pref * sqrt2 * w / den)
    return ev, od


def moved_pair_blocks(tab, N: int, ga, gb, g):
    """Parity blocks of the form in which the two zeros 1/2 + i ga, 1/2 + i gb on the
    line (and their mirror images) are replaced by the quadruple 1/2 +- delta +- i gamma,
    g = gamma - i delta:

        E' = E - 2 e(ga) e(ga)^T - 2 e(gb) e(gb)^T + 4 Re( e(g) e(g)^T ),  same for O.

    `tab` are the tables of the genuine form (zv.ccm_general.general_tables); ga, gb are
    arb enclosures of true zeros.  Returns (E', O') as arb_mat."""
    E, Om = ccm.parity_blocks(None, N, tab)
    L = tab["L"]
    ea, oa = parity_vectors(L, N, ga)
    eb, ob = parity_vectors(L, N, gb)
    eg, og = parity_vectors(L, N, g)
    ea = [x.real for x in ea]
    eb = [x.real for x in eb]
    oa = [x.real for x in oa]
    ob = [x.real for x in ob]
    rowsE = []
    for n in range(N + 1):
        rowsE.append([E[n, m] - 2 * ea[n] * ea[m] - 2 * eb[n] * eb[m]
                      + 4 * (eg[n] * eg[m]).real for m in range(N + 1)])
    rowsO = []
    for n in range(N):
        rowsO.append([Om[n, m] - 2 * oa[n] * oa[m] - 2 * ob[n] * ob[m]
                      + 4 * (og[n] * og[m]).real for m in range(N)])
    return arb_mat(rowsE), arb_mat(rowsO)


def bisect_threshold(sign, cstart, cmax, ratio: float = 1.06, rel: float = 2e-4,
                     on_step=None):
    """Generic search for the first cut-off with a negative eigenvalue.
    `sign(c: Fraction) -> bool` (True = certified negative eigenvalue).  Upward
    scan on a geometric grid from cstart, then bisection to relative width rel.
    Returns (c_pos, c_neg, note) (c_pos / c_neg may be None)."""
    def dyadic(x, bits):
        return Fraction(int(round(x * 2 ** bits)), 2 ** bits)

    c = Fraction(cstart)
    lo = hi = None
    while True:
        if sign(c):
            hi = c
            break
        lo = c
        nxt = dyadic(float(c) * ratio, 2)
        if nxt <= c:
            nxt = c + Fraction(1, 4)
        if nxt > cmax:
            break
        c = nxt
    if hi is None:
        return lo, None, "no negative eigenvalue up to c = %s" % lo
    if lo is None:
        return None, hi, "negative already at the first cut-off %s" % hi
    bits = 4
    while float(hi - lo) > rel * float(hi):
        mid = dyadic(float((lo + hi) / 2), bits)
        while not (lo < mid < hi):
            bits += 2
            mid = dyadic(float((lo + hi) / 2), bits)
        if sign(mid):
            hi = mid
        else:
            lo = mid
        if on_step:
            on_step(lo, hi)
    return lo, hi, ""
