"""L-functions beyond zeta for the "zeros from primes" universality test (experiment 15).

Contents
  DirichletL        a primitive Dirichlet character: values, root number, theta, density,
                    Hardy function and L-values through python-flint (Arb)
  find_zeros        all zeros of a real "Hardy function" on an interval, block by block; every
                    block is checked against the argument principle (count formula with the
                    exact S(T)), and refined until the number of sign changes agrees
  cut_sums          sum_j A_j cos(w_j t) + B_j sin(w_j t) on a uniform grid, reported at several
                    cut-offs (three-term recurrence in t, numba)
  prime_test        estimate every zero from "smooth count + prime sum cut at X = n - 1/2"
  bin_ratios        rms error by bins of u, compared with the random-matrix curve
  gue_curve         the random-matrix curve itself (recipe of experiment 6c, finer grid)
  Degree2L          a degree-2 L-function (holomorphic newform, analytic normalisation): values on
                    the critical line by the approximate functional equation with incomplete
                    gamma functions (Arb), count formula, prime-power coefficients

Formulas (s = 1/2 + i t, chi primitive mod q, chi(-1) = (-1)^a)

  Lambda(s, chi) = (q/pi)^((s+a)/2) Gamma((s+a)/2) L(s, chi) = eps * Lambda(1 - s, conj chi),
  eps = tau(chi) / (i^a sqrt q),  tau(chi) = sum_m chi(m) exp(2 pi i m / q),  |eps| = 1.

  theta_chi(t) = (t/2) ln(q/pi) + Im ln Gamma((1/2 + a + i t)/2) - arg(eps)/2
  Z(t) = exp(i theta_chi(t)) L(1/2 + i t, chi)   is real for every real t.

  Number of zeros with 0 < gamma <= t (t > 0), if arg(eps) is taken in (-pi, pi] and
  L(sigma, chi) has no zero for sigma >= 1/2 real:
      N(t) = theta_chi(t)/pi + S(t),   S(t) = (1/pi) arg L(1/2 + i t, chi)   (continuous from sigma = +inf)
  Prime sum, cut at X:
      S_X(t) = (1/pi) sum_{n = p^m <= X} Im( chi(n) n^(-i t) ) / (m sqrt n)
  Mean density of zeros: rho(t) = theta_chi'(t)/pi = [ln(q/pi) + Re psi((1/2 + a + i t)/2)] / (2 pi),
  which is ln(q t / 2 pi) / (2 pi) up to O(1/t^2).   u = ln X / (2 pi rho).
"""

from __future__ import annotations

import math
import time

import numpy as np
from numba import njit, prange
from scipy.special import digamma, loggamma

from . import primesum as ps


# ----------------------------------------------------------------------------------------------
# Dirichlet characters
# ----------------------------------------------------------------------------------------------
class DirichletL:
    """Primitive Dirichlet character chi_q(l, .) in Conrey's numbering (python-flint), q >= 1.

    q = 1 is zeta (then N(t) has the extra +1 of the pole: `pole` = 1)."""

    def __init__(self, q: int, l: int = 1, name: str | None = None, prec: int = 64):
        import flint

        self.q, self.l, self.prec = int(q), int(l), int(prec)
        self.name = name or f"chi{q}_{l}"
        chi = flint.dirichlet_char(self.q, self.l)
        if self.q > 1 and chi.conductor() != self.q:
            raise ValueError("character is not primitive")
        self.a = int(chi.parity())
        self.order = int(chi.order()) if self.q > 1 else 1
        self.is_real = bool(chi.is_real())
        old = flint.ctx.prec
        flint.ctx.prec = 80
        try:
            vals = []
            for n in range(self.q):
                v = chi(n)
                vals.append(complex(float(v.real.mid()), float(v.imag.mid())))
        finally:
            flint.ctx.prec = old
        self.values = np.array(vals)  # values[n mod q]
        if self.q == 1:
            self.values = np.array([1.0 + 0j])
        if self.is_real:
            self.values = np.round(self.values.real) + 0j
        self.pole = 1 if self.q == 1 else 0
        m = np.arange(self.q)
        tau = np.sum(self.values * np.exp(2j * np.pi * m / self.q)) if self.q > 1 else 1.0
        eps = tau / ((1j) ** self.a * math.sqrt(self.q))
        self.root_number = complex(eps)
        self.arg_eps = float(np.angle(eps))  # in (-pi, pi]
        if abs(abs(eps) - 1) > 1e-9:
            raise ValueError("root number does not have modulus 1")
        if self.is_real and abs(self.arg_eps) < 1e-9:
            self.arg_eps = 0.0
        self._chi = None

    def __getstate__(self):
        d = dict(self.__dict__)
        d["_chi"] = None
        return d

    # -- smooth part
    def theta(self, t):
        t = np.asarray(t, dtype=float)
        return 0.5 * t * math.log(self.q / math.pi) + np.imag(loggamma(0.5 * (0.5 + self.a + 1j * t))) - 0.5 * self.arg_eps

    def smooth(self, t):
        """Smooth part of the count of zeros in (0, t]."""
        return self.theta(t) / np.pi + self.pole

    def density(self, t):
        t = np.asarray(t, dtype=float)
        return (math.log(self.q / math.pi) + np.real(digamma(0.5 * (0.5 + self.a + 1j * t)))) / (2 * np.pi)

    # -- values through Arb
    def _char(self):
        import flint

        if self._chi is None:
            self._chi = flint.dirichlet_char(self.q, self.l)
        flint.ctx.prec = self.prec
        return self._chi

    def hardy(self, t: float) -> float:
        """A real function of t with the zeros of L(1/2 + i t, chi) (Arb's Hardy Z; the overall sign is Arb's)."""
        import flint

        chi = self._char()
        return float(chi.hardy_z(flint.acb(t)).real.mid())

    def L(self, sigma: float, t: float) -> complex:
        import flint

        chi = self._char()
        v = chi.l(flint.acb(sigma, t))
        return complex(float(v.real.mid()), float(v.imag.mid()))

    def S(self, T: float) -> float:
        """S(T) = (1/pi) arg L(1/2 + iT), by continuous variation of the argument from sigma = 12."""
        return _arg_continuous(lambda sig: self.L(sig, T)) / math.pi

    def count(self, T: float) -> float:
        """theta(T)/pi + pole + S(T): the number of zeros in (0, T]. An integer if T is not a zero."""
        return float(self.smooth(T)) + self.S(T)

    # -- prime-power coefficients of the fluctuation S_X(t) = sum_j A_j cos(w_j t) + B_j sin(w_j t)
    def prime_terms(self, limit: int):
        n, p, m = ps.prime_power_terms(int(limit))
        chi = self.values[n % self.q]
        keep = chi != 0
        n, m, chi = n[keep], m[keep], chi[keep]
        amp = 1.0 / (np.pi * m * np.sqrt(n.astype(float)))
        # (1/pi) Im(chi n^{-it}) / (m sqrt n) = amp * (Im chi * cos(t ln n) - Re chi * sin(t ln n))
        return n, np.log(n.astype(float)), amp * chi.imag, -amp * chi.real


def _arg_continuous(f, sigmas=(12.0, 7.0, 4.5, 3.2, 2.4, 1.9, 1.5, 1.25, 1.05, 0.9, 0.78, 0.68, 0.6, 0.55, 0.5), tol=0.35):
    """arg f(1/2) by continuous variation along the real segment from sigmas[0], where |f - 1| is tiny."""
    pts = list(sigmas)
    vals = [f(s) for s in pts]
    total = math.atan2(vals[0].imag, vals[0].real)
    i = 0
    while i < len(pts) - 1:
        r = vals[i + 1] / vals[i]
        d = math.atan2(r.imag, r.real)
        if abs(d) > tol and pts[i] - pts[i + 1] > 1e-9:
            mid = 0.5 * (pts[i] + pts[i + 1])
            pts.insert(i + 1, mid)
            vals.insert(i + 1, f(mid))
            continue
        total += d
        i += 1
    return total


# ----------------------------------------------------------------------------------------------
# zeros of a real function, with a block-by-block completeness check
# ----------------------------------------------------------------------------------------------
def _brent(f, a, b, fa, fb, xtol=2e-12):
    from scipy.optimize import brentq

    return brentq(f, a, b, xtol=xtol, rtol=8.9e-16)


def _scan_block(args):
    """Zeros in (ta, tb]. Returns dict(zeros, expected, found, rounds, evals)."""
    obj, ta, tb, n_a, n_b, pts_per_gap = args
    t0 = time.time()
    evals = [0]

    def f(t):
        evals[0] += 1
        return obj.hardy(t)

    expected = int(round(n_b - n_a))
    rho = float(max(obj.density(0.5 * (ta + tb)), obj.density(tb), 0.25))
    n = max(4, int(math.ceil((tb - ta) * rho * pts_per_gap)))
    ts = list(np.linspace(ta, tb, n + 1))
    zs = [f(t) for t in ts]

    def brackets():
        return [i for i in range(len(ts) - 1) if (zs[i] < 0) != (zs[i + 1] < 0)]

    rounds = 0
    while len(brackets()) < expected and rounds < 14:
        rounds += 1
        # places where |Z| has a local minimum without a change of sign: a close pair may hide there
        new = []
        for i in range(1, len(ts) - 1):
            s = zs[i] < 0
            if (zs[i - 1] < 0) == s and (zs[i + 1] < 0) == s and abs(zs[i]) <= abs(zs[i - 1]) and abs(zs[i]) <= abs(zs[i + 1]):
                new.append(0.5 * (ts[i - 1] + ts[i]))
                new.append(0.5 * (ts[i] + ts[i + 1]))
        # the two ends of the block
        for i in (0, len(ts) - 2):
            new.append(0.5 * (ts[i] + ts[i + 1]))
        if rounds in (5, 9, 12):  # nothing found by the local rule: halve the whole grid
            new = [0.5 * (ts[i] + ts[i + 1]) for i in range(len(ts) - 1)]
        new = sorted(set(new))
        merged = sorted(zip(ts + new, zs + [f(t) for t in new]))
        ts = [m[0] for m in merged]
        zs = [m[1] for m in merged]
    br = brackets()
    zeros = [_brent(f, ts[i], ts[i + 1], zs[i], zs[i + 1]) for i in br]
    return {"ta": ta, "tb": tb, "zeros": zeros, "expected": expected, "found": len(zeros), "rounds": rounds,
            "evals": evals[0], "seconds": time.time() - t0}


def _edge_count(args):
    """Count N(T) at a block edge; the edge is moved a little if the value is not close to an integer."""
    obj, T, shift = args
    for k in range(12):
        Tk = T + k * shift
        if Tk == 0.0:
            c = obj.count(0.0)
        else:
            c = obj.count(Tk)
        if abs(c - round(c)) < 0.02:
            return Tk, c
    return T, float("nan")


def find_zeros(obj, t_start: float, t_end: float, zeros_per_block: int = 80, pts_per_gap: float = 8.0,
               processes: int = 4, log=print):
    """All zeros of obj.hardy in (t_start', t_end'] (the ends are moved slightly so that the count is an integer).

    obj needs: hardy(t), density(t), count(T) (exact count of zeros in (0, T]).
    Returns dict with zeros (sorted), first_index (index of the first zero, 1-based, counted from t = 0),
    and the record of the block checks."""
    import multiprocessing as mp

    # block edges with about zeros_per_block zeros each
    edges = [t_start]
    while edges[-1] < t_end:
        rho = float(max(obj.density(edges[-1] + 1.0), 0.25))
        edges.append(min(t_end, edges[-1] + zeros_per_block / rho))
    shift = 0.137 / float(max(obj.density(t_end), 0.2))
    ctx = mp.get_context("fork")
    with ctx.Pool(processes) as pool:
        counted = pool.map(_edge_count, [(obj, T, shift) for T in edges], chunksize=1)
        edges = [c[0] for c in counted]
        counts = [c[1] for c in counted]
        bad_edges = [e for e, c in zip(edges, counts) if not np.isfinite(c)]
        if bad_edges:
            raise RuntimeError(f"count formula not integral at edges {bad_edges}")
        frac = max(abs(c - round(c)) for c in counts)
        log(f"  {len(edges)} block edges, count formula integral to {frac:.2e}; N({edges[0]:.3f}) = {round(counts[0])}, "
            f"N({edges[-1]:.3f}) = {round(counts[-1])}")
        jobs = [(obj, edges[i], edges[i + 1], counts[i], counts[i + 1], pts_per_gap) for i in range(len(edges) - 1)]
        blocks = []
        done = 0
        t0 = time.time()
        for b in pool.imap(_scan_block, jobs, chunksize=1):
            blocks.append(b)
            done += 1
            if done % max(1, len(jobs) // 10) == 0:
                log(f"  block {done}/{len(jobs)}  t = {b['tb']:.1f}  {time.time() - t0:.0f} s")
    zeros = np.array([z for b in blocks for z in b["zeros"]])
    mism = [(b["ta"], b["tb"], b["expected"], b["found"]) for b in blocks if b["expected"] != b["found"]]
    return {
        "zeros": zeros, "first_index": int(round(counts[0])) + 1, "t_start": edges[0], "t_end": edges[-1],
        "expected_total": int(round(counts[-1]) - round(counts[0])), "found_total": int(len(zeros)),
        "blocks": len(blocks), "blocks_refined": int(sum(b["rounds"] > 0 for b in blocks)),
        "mismatched_blocks": mism, "max_edge_fraction": float(frac),
        "evaluations": int(sum(b["evals"] for b in blocks)),
    }


# ----------------------------------------------------------------------------------------------
# prime sums on a uniform grid
# ----------------------------------------------------------------------------------------------
@njit(cache=True, parallel=True)
def cut_sums(t0, h, nt, omega, A, B, cut_index, block=256):
    """out[c, k] = sum_{j < cut_index[c]} A[j] cos(omega[j] t_k) + B[j] sin(omega[j] t_k),  t_k = t0 + k h.

    cut_index must be increasing. Each term obeys f(t + h) = 2 cos(h omega) f(t) - f(t - h); the recurrence
    is restarted from exact values every `block` grid points, so the rounding error stays near 1e-11.
    Four terms are advanced together (four independent chains: about 3 times faster)."""
    nc = cut_index.shape[0]
    out = np.zeros((nc, nt))
    nb = (nt + block - 1) // block
    twoc = 2.0 * np.cos(h * omega)
    for b in prange(nb):
        k0 = b * block
        m = min(nt, k0 + block) - k0
        acc = np.zeros(block)
        ta = t0 + k0 * h
        tb = ta + h
        j = 0
        for c in range(nc):
            stop = cut_index[c]
            while j + 4 <= stop:
                a0 = A[j] * math.cos(ta * omega[j]) + B[j] * math.sin(ta * omega[j])
                a1 = A[j] * math.cos(tb * omega[j]) + B[j] * math.sin(tb * omega[j])
                b0 = A[j + 1] * math.cos(ta * omega[j + 1]) + B[j + 1] * math.sin(ta * omega[j + 1])
                b1 = A[j + 1] * math.cos(tb * omega[j + 1]) + B[j + 1] * math.sin(tb * omega[j + 1])
                c0 = A[j + 2] * math.cos(ta * omega[j + 2]) + B[j + 2] * math.sin(ta * omega[j + 2])
                c1 = A[j + 2] * math.cos(tb * omega[j + 2]) + B[j + 2] * math.sin(tb * omega[j + 2])
                d0 = A[j + 3] * math.cos(ta * omega[j + 3]) + B[j + 3] * math.sin(ta * omega[j + 3])
                d1 = A[j + 3] * math.cos(tb * omega[j + 3]) + B[j + 3] * math.sin(tb * omega[j + 3])
                ca, cb, cc, cd = twoc[j], twoc[j + 1], twoc[j + 2], twoc[j + 3]
                acc[0] += a0 + b0 + c0 + d0
                if m > 1:
                    acc[1] += a1 + b1 + c1 + d1
                for k in range(2, m):
                    a2 = ca * a1 - a0
                    b2 = cb * b1 - b0
                    c2 = cc * c1 - c0
                    d2 = cd * d1 - d0
                    acc[k] += (a2 + b2) + (c2 + d2)
                    a0 = a1
                    a1 = a2
                    b0 = b1
                    b1 = b2
                    c0 = c1
                    c1 = c2
                    d0 = d1
                    d1 = d2
                j += 4
            while j < stop:
                a0 = A[j] * math.cos(ta * omega[j]) + B[j] * math.sin(ta * omega[j])
                a1 = A[j] * math.cos(tb * omega[j]) + B[j] * math.sin(tb * omega[j])
                ca = twoc[j]
                acc[0] += a0
                if m > 1:
                    acc[1] += a1
                for k in range(2, m):
                    a2 = ca * a1 - a0
                    acc[k] += a2
                    a0 = a1
                    a1 = a2
                j += 1
            for k in range(m):
                out[c, k0 + k] = acc[k]
    return out


@njit(cache=True)
def _solve_crossings(t0, h, count, zero, target, gap, err, ncross):
    """For each zero: the upward crossings of count - target within 1.5 gaps; the middle one is taken
    (same rule as experiments 6c and 6e), located by a cubic through four grid points."""
    nt = count.shape[0]
    for i in range(zero.shape[0]):
        lo = int(math.ceil((zero[i] - 1.5 * gap[i] - t0) / h))
        hi = int(math.ceil((zero[i] + 1.5 * gap[i] - t0) / h))
        lo = max(lo, 1)
        hi = min(hi, nt - 2)
        tg = target[i]
        nfound = 0
        for j in range(lo, hi - 1):
            if count[j] - tg < 0 and count[j + 1] - tg >= 0:
                nfound += 1
        ncross[i] = nfound
        if nfound == 0:
            err[i] = np.nan
            continue
        want = nfound // 2
        seen = 0
        jj = -1
        for j in range(lo, hi - 1):
            if count[j] - tg < 0 and count[j + 1] - tg >= 0:
                if seen == want:
                    jj = j
                    break
                seen += 1
        ym, y0, y1, y2 = count[jj - 1] - tg, count[jj] - tg, count[jj + 1] - tg, count[jj + 2] - tg
        x = -y0 / (y1 - y0)
        # cubic through x = -1, 0, 1, 2
        c0 = y0
        c1 = -ym / 3.0 - y0 / 2.0 + y1 - y2 / 6.0
        c2 = (ym + y1) / 2.0 - y0
        c3 = (y2 - ym) / 6.0 + (y0 - y1) / 2.0
        for _ in range(6):
            fx = c0 + x * (c1 + x * (c2 + x * c3))
            dx = c1 + x * (2 * c2 + 3 * x * c3)
            if dx <= 0:
                break
            xn = x - fx / dx
            if xn < 0.0:
                xn = 0.0
            if xn > 1.0:
                xn = 1.0
            if abs(xn - x) < 1e-13:
                x = xn
                break
            x = xn
        pos = t0 + (jj + x) * h
        err[i] = (pos - zero[i]) / gap[i]


def choose_cuts(n_terms: np.ndarray, nominal):
    """For nominal cut-offs X: number of terms used, the largest term used and the next term not used.
    Cut-offs that use the same set of terms are merged; cut-offs below the first term are dropped."""
    idx = np.searchsorted(n_terms, np.asarray(nominal), side="right")
    idx = np.unique(idx[idx > 0])
    last = n_terms[idx - 1]
    nxt = np.array([n_terms[i] if i < len(n_terms) else -1 for i in idx])
    return idx.astype(np.int64), last, nxt


def prime_test(zero, index, smooth_fn, density_fn, n_terms, omega, A, B, nominal_cuts, h=0.02, chunk=1500.0, log=None):
    """Estimate each zero from  smooth(t) + S_X(t) = index - 1/2  for every cut-off.

    Returns dict: err[zero, cut] in units of the local mean gap 1/density (nan: no crossing within 1.5 gaps),
    ncross, baseline (no primes), cut_last (largest n used), cut_next, gap, u (ln cut_last * gap / 2 pi)."""
    zero = np.asarray(zero, dtype=float)
    index = np.asarray(index, dtype=float)
    cut_index, last, nxt = choose_cuts(n_terms, nominal_cuts)
    nj = int(cut_index[-1])
    omega, A, B = omega[:nj].copy(), A[:nj].copy(), B[:nj].copy()
    gap = 1.0 / density_fn(zero)
    target = index - 0.5
    nz, nc = len(zero), len(cut_index)
    err = np.full((nz, nc), np.nan)
    ncross = np.zeros((nz, nc), dtype=np.int64)
    base = np.full(nz, np.nan)
    start = 0
    t_begin = time.time()
    while start < nz:
        stop = int(np.searchsorted(zero, zero[start] + chunk, side="right"))
        stop = max(stop, start + 1)
        z, g = zero[start:stop], gap[start:stop]
        margin = 2.0 * g.max() + 4 * h
        t0 = z[0] - margin
        nt = int(math.ceil((z[-1] + margin - t0) / h)) + 1
        t = t0 + h * np.arange(nt)
        smooth = smooth_fn(t)
        sums = cut_sums(t0, h, nt, omega, A, B, cut_index)
        e = np.empty(len(z))
        k = np.empty(len(z), dtype=np.int64)
        _solve_crossings(t0, h, smooth, z, target[start:stop], g, e, k)
        base[start:stop] = e
        for c in range(nc):
            _solve_crossings(t0, h, smooth + sums[c], z, target[start:stop], g, e, k)
            err[start:stop, c] = e
            ncross[start:stop, c] = k
        if log:
            log(f"   zeros {start}-{stop} of {nz} (t to {z[-1]:.0f}) done, {time.time() - t_begin:.0f} s")
        start = stop
    u = np.log(last.astype(float))[None, :] * gap[:, None] / (2 * np.pi)
    u_mid = 0.5 * (np.log(last.astype(float)) + np.log(np.where(nxt > 0, nxt, last).astype(float)))[None, :] * gap[:, None] / (2 * np.pi)
    return {"err": err, "ncross": ncross, "baseline": base, "cut_last": last, "cut_next": nxt, "gap": gap, "u": u, "u_mid": u_mid}


# ----------------------------------------------------------------------------------------------
# comparison with the random-matrix curve
# ----------------------------------------------------------------------------------------------
U_EDGES = np.array([0.1, 0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1.0, 1.15, 1.3, 1.5, 1.75, 2.0, 2.3, 2.6, 3.0])


def curve_fn(u_nodes, e_nodes):
    lu, le = np.log(np.asarray(u_nodes)), np.log(np.asarray(e_nodes))

    def f(u):
        return np.exp(np.interp(np.log(u), lu, le))

    return f


def bin_ratios(err, u, curve, rows=None, edges=U_EDGES, min_points=150, n_jack=20, groups=None, key=None):
    """rms error by bins of u against the curve.

    ratio = sqrt( sum err^2 / sum curve(u)^2 ) over the points of the bin, so the spread of u inside a
    bin does not matter. The statistical error is a jackknife over `n_jack` contiguous blocks of zeros
    (or over `groups`, an integer label per zero), which respects the correlation between neighbours.
    If `key` (same shape as u) is given, the points are binned by key instead of u (the prediction still uses u)."""
    if rows is None:
        rows = np.ones(err.shape[0], dtype=bool)
    idx = np.nonzero(rows)[0]
    e, uu = err[idx], u[idx]
    kk = uu if key is None else key[idx]
    pred2 = curve(uu) ** 2
    if groups is None:
        lab = (np.arange(len(idx)) * n_jack // max(1, len(idx))).astype(int)
    else:
        lab = np.unique(groups[idx], return_inverse=True)[1]
    nlab = lab.max() + 1 if len(lab) else 0
    out = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (kk >= lo) & (kk < hi)
        ok = sel & np.isfinite(e)
        npts = int(ok.sum())
        if npts < min_points:
            continue
        num = np.where(ok, e**2, 0.0)
        den = np.where(ok, pred2, 0.0)
        ratio = math.sqrt(num.sum() / den.sum())
        # jackknife
        num_g = np.array([num[lab == g].sum() for g in range(nlab)])
        den_g = np.array([den[lab == g].sum() for g in range(nlab)])
        use = den_g > 0
        ng = int(use.sum())
        if ng > 1:
            loo = np.sqrt((num.sum() - num_g[use]) / (den.sum() - den_g[use]))
            se = math.sqrt((ng - 1) / ng * np.sum((loo - loo.mean()) ** 2))
        else:
            se = float("nan")
        zeros_in = int(np.any(ok, axis=1).sum())
        out.append({
            "u_lo": float(lo), "u_hi": float(hi), "u": float(np.exp(np.mean(np.log(uu[ok])))), "key": float(np.mean(kk[ok])),
            "rms": float(math.sqrt(num.sum() / npts)), "predicted": float(math.sqrt(den.sum() / npts)),
            "ratio": float(ratio), "ratio_err": float(se), "points": npts, "zeros": zeros_in,
            "no_crossing": int((sel & ~np.isfinite(e)).sum()),
        })
    return out


FINE = 64
EDGE = 0.15


@njit(cache=True)
def _staircase_cross(count, x, L, n_grid, lo, hi, err):
    step = L / n_grid
    for n in range(lo, hi):
        target = n + 0.5
        a = int((x[n] - 1.5) / L * n_grid)
        b = int((x[n] + 1.5) / L * n_grid)
        nf = 0
        for i in range(a, b - 1):
            if count[i] - target < 0 and count[i + 1] - target >= 0:
                nf += 1
        if nf == 0:
            err[n - lo] = np.nan
            continue
        want = nf // 2
        seen = 0
        for i in range(a, b - 1):
            if count[i] - target < 0 and count[i + 1] - target >= 0:
                if seen == want:
                    s0 = count[i] - target
                    s1 = count[i + 1] - target
                    err[n - lo] = i * step + step * (-s0) / (s1 - s0) - x[n]
                    break
                seen += 1


def staircase_errors(x: np.ndarray, u_values) -> np.ndarray:
    """Recipe of experiment 6c: points x (mean gap 1) on a circle; the staircase keeps only the waves with
    frequency <= u cycles per gap; point n is estimated where it crosses n - 1/2.
    Returns rms error (in gaps) of the central 70% of the points, for every u."""
    x = x - x[0] + 0.5
    N = len(x)
    L = x[-1] + 0.5
    m_max = int(np.floor(max(u_values) * L))
    m = np.arange(1, m_max + 1)
    c = np.zeros(m_max, dtype=complex)
    for a in range(0, m_max, 512):
        c[a:a + 512] = np.exp(-2j * np.pi * np.outer(m[a:a + 512], x) / L).sum(axis=1)
    c /= np.pi * m
    n_grid = int(2 ** np.ceil(np.log2(FINE * L)))
    y = np.arange(n_grid) * (L / n_grid)
    lo, hi = int(EDGE * N), int((1 - EDGE) * N)
    out = np.zeros(len(u_values))
    ramp = N * y / L - x.sum() / L + N / 2
    for k, u in enumerate(u_values):
        keep = int(np.floor(u * L))
        spec = np.zeros(n_grid, dtype=complex)
        spec[1:keep + 1] = c[:keep]
        wave = np.imag(np.fft.ifft(spec) * n_grid)
        err = np.empty(hi - lo)
        _staircase_cross(ramp + wave, x, L, n_grid, lo, hi, err)
        err = err[np.isfinite(err)]
        out[k] = np.sqrt(np.mean(err**2))
    return out


# ----------------------------------------------------------------------------------------------
# degree 2: holomorphic newforms
# ----------------------------------------------------------------------------------------------
def eta_product_coeffs(exponents: dict, shift: int, nmax: int):
    """Coefficients a(1..nmax) (Python ints) of q^shift * prod_d prod_n (1 - q^(d n))^(e_d)."""
    import flint

    size = nmax - shift + 1

    def euler(d):  # prod (1 - q^(d n)) by the pentagonal number theorem
        co = [0] * size
        k = 0
        while True:
            done = True
            for kk in (k, -k) if k else (0,):
                e = d * kk * (3 * kk - 1) // 2
                if e < size:
                    co[e] += -1 if kk % 2 else 1
                    done = False
            if done:
                break
            k += 1
        return flint.fmpz_poly(co)

    prod = flint.fmpz_poly([1])
    for d, e in exponents.items():
        base = euler(d)
        pw = flint.fmpz_poly([1])
        b = base
        ee = e
        while ee:  # binary powering, truncated
            if ee & 1:
                pw = pw.mul_low(b, size)
            ee >>= 1
            if ee:
                b = b.mul_low(b, size)
        prod = prod.mul_low(pw, size)
    co = [int(v) for v in prod.coeffs()]
    co += [0] * (size - len(co))
    return [0] * shift + co  # index n -> a(n); a(0..shift-1) = 0


class Degree2L:
    """L(s, f) = sum a_n n^(-s) of a holomorphic newform of weight k and level N with real coefficients,
    analytic normalisation a_n = A_n / n^((k-1)/2), critical line Re s = 1/2.

      Lambda(s) = (sqrt N / 2 pi)^s Gamma(s + (k-1)/2) L(s) = eps * Lambda(1 - s),   eps = +1 or -1
      (sqrt N / 2 pi)^((k-1)/2) Lambda(s) = sum_n A_n [ F(s + (k-1)/2, n) + eps F(1 - s + (k-1)/2, n) ],
      A_n = integer coefficient of the form,  F(w, n) = (2 pi n / sqrt N)^(-w) Gamma(w, 2 pi n / sqrt N)
      (incomplete gamma function; an exact identity: the Mellin transform of f(iy / sqrt N) split at y = 1)

      theta(t) = t ln(sqrt N / 2 pi) + Im ln Gamma(k/2 + i t)   (eps = +1; for eps = -1 subtract pi/2)
      Z(t) = exp(i theta(t)) L(1/2 + i t) = Lambda(1/2 + i t) / |gamma factor| / sqrt(eps)  real
      N(t) = theta(t)/pi + S(t)   (zeros with 0 < gamma <= t; a zero at t = 0, if any, not counted)
      density rho(t) = [ln(sqrt N / 2 pi) + Re psi(k/2 + i t)] / pi
      S_X(t) = -(1/pi) sum_{p^m <= X} c(p^m) sin(m t ln p) / (m p^(m/2)),  c(p^m) = alpha_p^m + beta_p^m
    """

    def __init__(self, name: str, weight: int, level: int, eps: int, int_coeffs, guard_bits: int = 64, a_norm=None):
        self.name, self.k, self.N, self.eps = name, int(weight), int(level), int(eps)
        self.A = int_coeffs  # A[n], Python ints, index 0 unused (as many as the functional equation needs)
        self.a_norm = a_norm  # optional float array: a_norm[p] = A_p / p^((k-1)/2) for the primes of the prime sum
        self.guard = guard_bits
        self.pole = 0
        self._cache = {}

    def __getstate__(self):
        d = dict(self.__dict__)
        d["_cache"] = {}
        return d

    def theta(self, t):
        t = np.asarray(t, dtype=float)
        th = t * math.log(math.sqrt(self.N) / (2 * math.pi)) + np.imag(loggamma(self.k / 2 + 1j * t))
        return th - (math.pi / 2 if self.eps < 0 else 0.0)

    def smooth(self, t):
        return self.theta(t) / np.pi

    def density(self, t):
        t = np.asarray(t, dtype=float)
        return (math.log(math.sqrt(self.N) / (2 * math.pi)) + np.real(digamma(self.k / 2 + 1j * t))) / np.pi

    def _setup(self, prec, nterms):
        import flint

        key = (prec, nterms)
        if key not in self._cache:
            flint.ctx.prec = prec
            x = [None] + [2 * flint.arb.pi() * n / flint.arb(self.N).sqrt() for n in range(1, nterms + 1)]
            a = [None] + [flint.fmpz(self.A[n]) for n in range(1, nterms + 1)]
            self._cache = {key: (x, a)}
        return self._cache[key]

    def completed(self, sigma: float, t: float):
        """(sqrt N / 2 pi)^((k-1)/2) Lambda(sigma + i t) as an acb, with precision chosen from t."""
        import flint

        tt = abs(float(t))
        prec = int(self.guard + 64 + 2.3 * tt + 8 * self.k)  # e^{-pi t/2} costs 2.27 bits per unit of t
        # terms: Gamma(w, x) ~ x^(w-1) e^(-x); stop when e^(-x) is below 2^(-prec) relative
        xmax = prec * math.log(2) + 20 + (self.k / 2 + 1) * math.log(prec)
        nterms = int(math.ceil(xmax * math.sqrt(self.N) / (2 * math.pi))) + 2
        if nterms > len(self.A) - 1:
            raise ValueError("not enough coefficients")
        x, a = self._setup(prec, nterms)
        flint.ctx.prec = prec
        s = flint.acb(sigma, t)
        half = flint.arb(self.k - 1) / 2
        w1 = s + half
        w2 = 1 - s + half
        tot = flint.acb(0)
        for n in range(1, nterms + 1):
            if self.A[n] == 0:
                continue
            xn = flint.acb(x[n])
            f1 = xn.gamma_upper(w1) * (-w1 * x[n].log()).exp()
            f2 = xn.gamma_upper(w2) * (-w2 * x[n].log()).exp()
            tot += a[n] * (f1 + self.eps * f2)
        return tot

    def _gamma_factor(self, sigma, t):
        import flint

        w = flint.acb(sigma, t) + flint.arb(self.k - 1) / 2
        return ((flint.arb(self.N).sqrt() / (2 * flint.arb.pi())).log() * w).exp() * w.gamma()

    def L(self, sigma: float, t: float) -> complex:
        lam = self.completed(sigma, t)
        v = lam / self._gamma_factor(sigma, t)
        return complex(float(v.real.mid()), float(v.imag.mid()))

    def hardy(self, t: float) -> float:
        """Z(t) = Lambda(1/2 + it) / |gamma factor|  (times -i if eps = -1); real."""
        lam = self.completed(0.5, t)
        g = self._gamma_factor(0.5, t)
        v = lam / abs(g)
        if self.eps < 0:
            return float(v.imag.mid())
        return float(v.real.mid())

    def hardy_check(self, t: float):
        """(real part, imaginary part, radius) of Lambda(1/2+it)/|gamma factor|: the wrong part must vanish."""
        lam = self.completed(0.5, t)
        v = lam / abs(self._gamma_factor(0.5, t))
        return float(v.real.mid()), float(v.imag.mid()), float(v.real.rad()) + float(v.imag.rad())

    def S(self, T: float) -> float:
        if T == 0.0:
            return 0.0
        return _arg_continuous(lambda sig: self.L(sig, T)) / math.pi

    def count(self, T: float) -> float:
        return float(self.smooth(T)) + self.S(T)

    def prime_terms(self, limit: int):
        """Terms of S_X: n = p^m <= limit with c(p^m) = alpha^m + beta^m (good p), a_p^m (p | N)."""
        primes = ps.primes_up_to(int(limit))
        ns, cs, ms = [], [], []
        half = (self.k - 1) / 2
        for p in primes:
            p = int(p)
            ap = float(self.a_norm[p]) if self.a_norm is not None else float(self.A[p]) / float(p) ** half
            good = self.N % p != 0
            c_prev, c_cur = 2.0, ap  # c_0 = 2, c_1 = a_p ; c_m = a_p c_{m-1} - c_{m-2}
            pm, m = p, 1
            while pm <= limit:
                ns.append(pm)
                cs.append(c_cur if good else ap**m)
                ms.append(m)
                c_prev, c_cur = c_cur, ap * c_cur - c_prev
                pm *= p
                m += 1
        n = np.array(ns, dtype=np.int64)
        c = np.array(cs)
        m = np.array(ms, dtype=float)
        order = np.argsort(n, kind="stable")
        n, c, m = n[order], c[order], m[order]
        amp = c / (np.pi * m * np.sqrt(n.astype(float)))
        return n, np.log(n.astype(float)), np.zeros(len(n)), -amp


# ----------------------------------------------------------------------------------------------
# real primitive characters of large modulus: values by the approximate functional equation
# ----------------------------------------------------------------------------------------------
class RealCharAFE(DirichletL):
    """Real primitive character mod q (root number +1). L-values from the exact identity

        Lambda(s) = (q/pi)^((s+a)/2) Gamma((s+a)/2) L(s, chi)
                  = sum_n chi(n) n^a [ G((s+a)/2, pi n^2/q) + G((1-s+a)/2, pi n^2/q) ],   G(w, x) = x^(-w) Gamma(w, x),

    (Mellin transform of the theta function of chi, split at 1), with Arb's incomplete gamma function.
    The cost is about sqrt(q) terms, against about q for the Hurwitz-zeta formula used by Arb's own
    Dirichlet L-function. On the critical line the second bracket is the conjugate of the first."""

    def __init__(self, q: int, l: int | None = None, name: str | None = None):
        super().__init__(q, q - 1 if l is None else l, name=name)
        if not self.is_real or abs(self.root_number - 1) > 1e-6:
            raise ValueError("RealCharAFE needs a real primitive character")
        self._afe = {}

    def __getstate__(self):
        d = super().__getstate__()
        d["_afe"] = {}
        return d

    def _afe_setup(self, t):
        import flint

        prec = 96 + int(1.2 * abs(t))  # |Gamma((s+a)/2)| ~ exp(-pi t/4): 1.13 bits per unit of t
        prec = 32 * ((prec + 31) // 32)
        if prec not in self._afe:
            flint.ctx.prec = prec
            xmax = prec * math.log(2) + 8
            nterms = int(math.ceil(math.sqrt(xmax * self.q / math.pi))) + 1
            terms = []
            for n in range(1, nterms + 1):
                c = int(round(self.values[n % self.q].real))
                if c == 0:
                    continue
                x = flint.arb.pi() * n * n / self.q
                terms.append((c * n**self.a, flint.acb(x), x.log()))
            self._afe = {prec: terms}
        flint.ctx.prec = prec
        return self._afe[prec]

    def completed(self, sigma: float, t: float):
        import flint

        terms = self._afe_setup(t)
        s = flint.acb(sigma, t)
        w1 = (s + self.a) / 2
        tot = flint.acb(0)
        if sigma == 0.5:
            for c, x, lx in terms:
                tot += c * x.gamma_upper(w1) * (-w1 * lx).exp()
            return flint.acb(2 * tot.real)
        w2 = (1 - s + self.a) / 2
        for c, x, lx in terms:
            tot += c * (x.gamma_upper(w1) * (-w1 * lx).exp() + x.gamma_upper(w2) * (-w2 * lx).exp())
        return tot

    def _gamma_factor(self, sigma, t):
        import flint

        w = (flint.acb(sigma, t) + self.a) / 2
        return ((flint.arb(self.q) / flint.arb.pi()).log() * w).exp() * w.gamma()

    def hardy(self, t: float) -> float:
        lam = self.completed(0.5, t)
        g = self._gamma_factor(0.5, t)
        return float((lam.real / abs(g)).mid())

    def L(self, sigma: float, t: float) -> complex:
        v = self.completed(sigma, t) / self._gamma_factor(sigma, t)
        return complex(float(v.real.mid()), float(v.imag.mid()))


def cache_zeros(obj, path, t1, t2, processes=4, zeros_per_block=80, extra=None, log=print):
    """find_zeros + the check of the smooth count at the zeros; saved as npz (zeros, index, info) and json."""
    import json

    t0 = time.time()
    r = find_zeros(obj, t1, t2, zeros_per_block=zeros_per_block, processes=processes, log=log)
    z = r["zeros"]
    idx = r["first_index"] + np.arange(len(z))
    off = obj.smooth(z) - (idx - 0.5)
    info = {k: v for k, v in r.items() if k != "zeros"}
    info.update({"name": obj.name, "seconds": time.time() - t0, "mean_offset": float(off.mean()),
                 "max_abs_offset": float(np.abs(off).max()),
                 "min_gap_in_mean_gaps": float(np.min(np.diff(z) * obj.density(z[1:]))) if len(z) > 1 else None})
    info.update(extra or {})
    np.savez(path, zeros=z, index=idx, info=json.dumps(info))
    path.with_suffix(".json").write_text(json.dumps(info, indent=1))
    return info
