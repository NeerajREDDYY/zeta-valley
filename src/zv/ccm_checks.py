"""Checks and controls for the Weil-form (CCM) matrix (Experiment 17).

This module adds nothing to the construction in `zv.ccm` / `zv.ccm_general`
(neither file is changed).  It contains

1.  a lean "eigenvalue closest to a shift" routine for one parity block
    (approximate solves, then a rigorous Rayleigh quotient and residual), and
    an inertia certificate (LDL^T in ball arithmetic) that the value found is
    the smallest eigenvalue of the block.  Used for sweeps in the matrix
    size N up to several thousand, where the full pipeline of
    `zv.ccm_general.run_general` is too slow;

2.  the zero side of the form: for a real coefficient vector x of one parity
    block, xhat(z) = sum_n x_n ehat_n(z), with
        Vhat_n(z) = 2 L^(-1/2) sin(z L/2) / (z - w_n),   w_n = 2 pi n / L,
        even block:  ehat_0 = Vhat_0,  ehat_n = (Vhat_n + Vhat_-n)/sqrt 2
        odd  block:  ohat_n = (Vhat_n - Vhat_-n)/sqrt 2,
    so that  <x, tau x> = sum over all zeros rho = 1/2 + i g of xhat(g)^2
    (g real for a zero on the line; a quadruple g, -g, conj g, -conj g for a
    zero off the line);

3.  the rank-two matrix that one quadruple of zeros contributes to a parity
    block, so that the quadruple can be removed from the form, or moved onto
    the line, exactly;

4.  matrices of the single terms of the form (pole, archimedean, one prime,
    one prime with a displaced position) for the sensitivity controls.

Everything uses the current Arb precision (flint.ctx.prec).
"""
from __future__ import annotations

from flint import acb, arb, arb_mat, ctx

from . import ccm
from . import ccm_general as cg

__all__ = [
    "blocks", "closest_eigen", "certify_lowest", "inertia", "lowest_certified",
    "ehat_vector", "xhat", "quadruple_matrix", "zeta_parts", "prime_term_tables",
    "block_from_tables", "full_from_tables", "rayleigh_form", "matvec_form",
]


# --------------------------------------------------------------------------
# parity blocks and eigenvalues
# --------------------------------------------------------------------------
def blocks(spec: cg.LSpec, cutoff, N: int):
    """(tables, even block, odd block) of the Weil-form matrix."""
    tab = cg.general_tables(spec, cutoff, N)
    E, Om = ccm.parity_blocks(None, N, tab)
    return tab, E, Om


def _col(vals):
    return arb_mat(len(vals), 1, list(vals))


def closest_eigen(M: arb_mat, shift=None, x0=None, max_solves: int = 8,
                  rel_tol: float = 1e-25):
    """Eigenvalue of the symmetric ball matrix M closest to `shift`
    (default 0): inverse iteration with approximate solves on the midpoint
    matrix, stopped when the Rayleigh quotient is stable to `rel_tol`.

    Returns (mu, r, x, solves): x is an exact (midpoint) column vector, mu
    its Rayleigh quotient in ball arithmetic and r a rigorous bound of
    ||M x - mu x|| / ||x||, so that every symmetric matrix inside M has an
    eigenvalue in [mu - r, mu + r].  That this eigenvalue is the one closest
    to the shift, or the lowest one, is NOT proved here: use
    `certify_lowest`."""
    n = M.nrows()
    Mmid = cg._mid_mat(M)
    if shift is not None:
        sh = arb(arb(shift).mid())
        A = arb_mat([[Mmid[i, j] - (sh if i == j else 0) for j in range(n)]
                     for i in range(n)])
    else:
        A = Mmid
    if x0 is None:
        x = _col([arb(1) / (1 + i) for i in range(n)])
    else:
        x = _col([arb(arb(t).mid()) for t in x0])
    x = cg._normalised_mid(x)
    xx, mu, r = cg._rayleigh(M, x)
    solves = 0
    tol = arb(rel_tol)
    for solves in range(1, max_solves + 1):
        try:
            y = A.solve(x, algorithm="approx")
        except ZeroDivisionError:
            break
        if not all(y[i, 0].is_finite() for i in range(n)):
            break
        y = cg._normalised_mid(y)
        xx2, mu2, r2 = cg._rayleigh(M, y)
        done = bool(abs(mu2 - mu) < tol * abs(mu2)) and not bool(r2 < r / 4)
        if r2 < r or solves == 1:
            x, xx, mu, r = y, xx2, mu2, r2
        else:
            break
        if done:
            break
    return mu, r, x, solves


def inertia(M: arb_mat, sigma) -> int | None:
    """Certified number of eigenvalues of M below sigma (None = undecided at
    this precision).  LDL^T without pivoting in ball arithmetic."""
    return cg.inertia_below(M, arb(sigma))


def certify_lowest(M: arb_mat, mu: arb, r: arb, rel: float = 1e-6):
    """Given a certified eigenvalue enclosure [mu - r, mu + r] of M, try to
    prove that it is the smallest eigenvalue: the number of eigenvalues below
    sigma = mu - rel |mu| must be 0 (then lambda_min >= sigma, and
    lambda_min <= mu + r always holds).

    Returns {"lowest": True/False/None, "below_sigma": count or None,
    "sigma": sigma}.  None means undecided at this precision."""
    sigma = arb((mu - arb(rel) * abs(mu)).mid())
    if not (mu - r > sigma):
        return {"lowest": None, "below_sigma": None, "sigma": sigma}
    k = inertia(M, sigma)
    return {"lowest": (None if k is None else (k == 0)), "below_sigma": k,
            "sigma": sigma}


def lowest_certified(M: arb_mat, shift=None, x0=None, certify: bool = True):
    """`closest_eigen` followed by `certify_lowest`.  Returns a dict with
    mu, r, x, sign (+1/-1/0 certified sign of the eigenvalue found),
    lowest (True if proved to be the smallest eigenvalue)."""
    mu, r, x, solves = closest_eigen(M, shift=shift, x0=x0)
    sign = 1 if (mu - r > 0) else (-1 if (mu + r < 0) else 0)
    out = {"mu": mu, "r": r, "x": x, "solves": solves, "sign": sign,
           "lowest": None, "below_sigma": None}
    if certify:
        c = certify_lowest(M, mu, r)
        out["lowest"] = c["lowest"]
        out["below_sigma"] = c["below_sigma"]
    return out


# --------------------------------------------------------------------------
# zero side
# --------------------------------------------------------------------------
def ehat_vector(L: arb, N: int, z, parity: str = "even"):
    """Values at the complex point z of the Fourier transforms of the basis
    functions of one parity block, as a list of acb.

    even: [ehat_0, ..., ehat_N],  ehat_0 = 2 L^-1/2 sin(zL/2)/z,
          ehat_n = 2 L^-1/2 sin(zL/2) sqrt2 z/(z^2 - w_n^2)
    odd:  [ohat_1, ..., ohat_N],  ohat_n = 2 L^-1/2 sin(zL/2) sqrt2 w_n/(z^2 - w_n^2)
    """
    z = acb(z)
    pref = 2 * (z * L / 2).sin() / L.sqrt()
    d = 2 * arb.pi() / L
    sqrt2 = arb(2).sqrt()
    z2 = z * z
    if parity == "even":
        out = [pref / z]
        for n in range(1, N + 1):
            wn = d * n
            out.append(pref * sqrt2 * z / (z2 - wn * wn))
        return out
    out = []
    for n in range(1, N + 1):
        wn = d * n
        out.append(pref * sqrt2 * wn / (z2 - wn * wn))
    return out


def xhat(x, L: arb, N: int, z, parity: str = "even"):
    """xhat(z) = sum_n x_n (basis transform)_n(z) for a block vector x
    (list of arb, length N+1 for even, N for odd)."""
    eh = ehat_vector(L, N, z, parity)
    tot = acb(0)
    for xi, e in zip(x, eh):
        tot = tot + xi * e
    return tot


def quadruple_matrix(L: arb, N: int, g, parity: str = "even"):
    """Contribution to one parity block of the zeros {g, -g, conj g, -conj g}
    (g complex, Im g != 0: a zero off the line and its three mirror images):

        Q = sum over the four points of  bhat(z) bhat(z)^T  = 4 Re[bhat(g) bhat(g)^T]
          = 4 (a a^T - b b^T),   bhat(g) = a + i b.

    For a real g (a pair +-g of zeros on the line, each simple) the
    contribution is 2 a a^T; use `multiplicity` scaling outside.
    Returns (Q as arb_mat, a, b)."""
    eh = ehat_vector(L, N, g, parity)
    a = [e.real for e in eh]
    b = [e.imag for e in eh]
    n = len(eh)
    rows = [[4 * (a[i] * a[j] - b[i] * b[j]) for j in range(n)] for i in range(n)]
    return arb_mat(rows), a, b


def rayleigh_form(M: arb_mat, x):
    """x^T M x / x^T x for a list x of arb (ball arithmetic)."""
    n = M.nrows()
    col = _col(x)
    Mx = M * col
    xx = sum((t * t for t in x), arb(0))
    return sum((x[i] * Mx[i, 0] for i in range(n)), arb(0)) / xx


def matvec_form(M: arb_mat, x):
    n = M.nrows()
    Mx = M * _col(x)
    return [Mx[i, 0] for i in range(n)]


# --------------------------------------------------------------------------
# single terms of the zeta form (sensitivity controls)
# --------------------------------------------------------------------------
def _zero_tables(tab):
    N = tab["N"]
    z = [arb(0)] * (N + 1)
    return {"L": tab["L"], "N": N, "alpha": list(z), "gamma": list(z),
            "beta": list(z), "psin": list(z), "pdiag": list(z),
            "u": tab["u"], "v": tab["v"], "pref": arb(0)}


def prime_term_tables(L: arb, N: int, terms):
    """Tables (psin, pdiag) of  sum over terms (y, coef) of
    coef * q(U_n, U_m)(y),  0 <= y <= L:  psin[n] = (1/pi) sum coef sin(w_n y),
    pdiag[n] = sum coef 2 (1 - y/L) cos(w_n y).  `terms` = list of (y, coef)
    as arb; a term with y > L is skipped (it is outside the support)."""
    pi = arb.pi()
    w = [2 * pi * n / L for n in range(N + 1)]
    psin = [arb(0)] * (N + 1)
    pdiag = [arb(0)] * (N + 1)
    for y, coef in terms:
        if y > L:
            continue
        hat = 2 * (1 - y / L)
        for n in range(N + 1):
            s, co = (w[n] * y).sin_cos()
            psin[n] = psin[n] + coef * s
            pdiag[n] = pdiag[n] + coef * hat * co
    return [x / pi for x in psin], pdiag


def zeta_parts(cutoff, N: int):
    """The zeta form split into its terms.  Returns a dict of table sets (in
    the format of `zv.ccm.weil_tables`), each of which assembles to the
    matrix of ONE term with the sign it has in tau:

        "pole"   : + W_{0,2}
        "arch"   : - W_R
        "p<p>"   : - W_p   for every prime p <= cutoff (all its powers)
        "total"  : tau = W_{0,2} - W_R - sum_p W_p

    so that tau = pole + arch + sum_p p<p> entry by entry."""
    spec = cg.zeta_spec()
    tab = cg.general_tables(spec, cutoff, N)
    L = tab["L"]
    parts = {"total": tab}
    pole = _zero_tables(tab)
    pole["pref"] = tab["pref"]
    parts["pole"] = pole
    arch = _zero_tables(tab)
    arch["alpha"] = tab["alpha"]
    arch["gamma"] = tab["gamma"]
    arch["beta"] = tab["beta"]
    parts["arch"] = arch
    by_prime = {}
    for k, p in ccm.prime_powers(cutoff):
        by_prime.setdefault(p, []).append(k)
    for p, ks in by_prime.items():
        terms = [(arb(k).log(), arb(p).log() / arb(k).sqrt()) for k in ks]
        psin, pdiag = prime_term_tables(L, N, terms)
        t = _zero_tables(tab)
        t["psin"] = psin
        t["pdiag"] = pdiag
        parts["p%d" % p] = t
    return parts


def block_from_tables(tab, parity: str = "even"):
    """One parity block assembled from a table set."""
    E, Om = ccm.parity_blocks(None, tab["N"], tab)
    return E if parity == "even" else Om


def full_from_tables(tab):
    """Full (2N+1) x (2N+1) matrix assembled from a table set."""
    return ccm.weil_matrix(None, tab["N"], tables=tab)
