"""Experiment 28, shared tools: the ground state at high precision, its transform F, and the zeros.

Notation (the same in all exp28 scripts and in writeup/exp28_report.md):

    c            cut-off, L = ln c, t_j = 2 pi j / L   (the ring points)
    xi           ground vector of the truncated Weil matrix, |j| <= N, even, UNIT norm
    eps          its eigenvalue (the lowest one)
    S(z)         sum over j of xi_j / (z - t_j)
    F(z)         2 L^(-1/2) sin(z L / 2) S(z)       transform of the ground state;
                 (1 / 2 pi) * integral of F(t)^2 dt = 1
    z_k          k-th positive zero of S (so of F), gamma_k the k-th zeta zero

Everything here is computed with python-flint (Arb) numbers at a chosen working precision.
The ground state itself comes from the project library (zv.ccm.ground_state_fast), which
certifies it. All later numbers (zeros by Newton steps, sums over zeros) are numerical: they
carry Arb error radii, which are checked, but they are not presented as certified.

Stored files (results/exp28/runs/):
    gs_c<c>_N<N>.json      ground state (unit norm), all digits of the working precision
"""
from __future__ import annotations

import json
import math
import resource
import time

from flint import acb, arb, ctx

from zv import RESULTS
from zv import ccm

OUT = RESULTS / "exp28"
RUNS = OUT / "runs"


def digits_of(prec: int) -> int:
    return int(prec * 0.30103) + 3


def s_full(x: arb, prec: int) -> str:
    """Midpoint of an Arb number as a decimal string with all digits of the precision."""
    return x.mid().str(digits_of(prec), radius=False)


def s40(x: arb) -> str:
    return x.mid().str(40, radius=False)


def rel_radius(x: arb) -> float:
    """Radius of x divided by |midpoint| (inf if the midpoint is 0)."""
    m = abs(x.mid())
    if not (m > 0):
        return float("inf")
    return float((x.rad() / m).abs_upper())


def peak_gb() -> float:
    """Largest memory this process has used so far, in GB (macOS reports bytes)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9


def needed_bits(eps_float_log2: float) -> int:
    """The rule of the task: at least 3.5 * log2(1/eps) + 300 bits."""
    return int(3.5 * eps_float_log2 + 300)


# ----------------------------------------------------------------------------------------
# ground state
# ----------------------------------------------------------------------------------------
def gs_path(c: int, N: int, prec: int | None = None):
    if prec is None:
        return RUNS / ("gs_c%d_N%d.json" % (c, N))
    return RUNS / ("gs_c%d_N%d_p%d.json" % (c, N, prec))


def compute_ground(c: int, N: int, prec: int, tag_prec: bool = False):
    """Certified ground state with the project library; stores it with unit norm."""
    path = gs_path(c, N, prec if tag_prec else None)
    if path.exists():
        return json.load(open(path))
    RUNS.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    with ccm.working_precision(prec):
        tab = ccm.weil_tables(c, N)
        gs = ccm.ground_state_fast(c, N, tab)
        xi = gs["xi"]                                   # sum over all j of xi_j = 1
        nrm = (xi[0] * xi[0] + 2 * sum((x * x for x in xi[1:]), arb(0))).sqrt()
        xu = [x / nrm for x in xi]                      # unit norm
        eps = gs["even_eigs"][0]
        out = {
            "cutoff": c, "N": N, "prec_bits": prec,
            "L": s_full(tab["L"], prec),
            "eps": s_full(eps, prec),
            "eps_rel_radius": rel_radius(eps),
            "xi_unit": [s_full(x, prec) for x in xu],
            "xi_max_radius": max(float(x.rad()) for x in xu),
            "sum_xi_unit": s_full(xu[0] + 2 * sum(xu[1:], arb(0)), prec),
            "simple_even": bool(gs["simple_even"]),
            "seconds": time.time() - t0,
            "peak_memory_gb": peak_gb(),
        }
    path.write_text(json.dumps(out))
    return out


class Ground:
    """The stored ground state, loaded at a working precision, with F and its derivatives."""

    def __init__(self, c: int, N: int, prec: int | None = None, file_prec: int | None = None):
        d = json.load(open(gs_path(c, N, file_prec)))
        self.c, self.N = c, N
        self.file_prec = d["prec_bits"]
        self.prec = prec or d["prec_bits"]
        ctx.prec = self.prec
        self.L = arb(c).log()
        self.eps = arb(d["eps"])
        self.xi = [arb(v) for v in d["xi_unit"]]
        self.xi_radius = d["xi_max_radius"]
        self.d = 2 * arb.pi() / self.L
        self.t = [self.d * n for n in range(N + 1)]            # ring points t_n
        self.p = [x * x for x in self.t]                       # t_n^2
        self.A0 = self.xi[0] + 2 * sum(self.xi[1:], arb(0))    # sum over all j of xi_j
        self.cn = [2 * self.xi[n] * self.p[n] for n in range(N + 1)]
        self.pref = 2 / self.L.sqrt()
        self.eps_log2 = -float(self.eps.log()) / math.log(2)

    # z S(z) = A0 + sum_{n>=1} c_n / (z^2 - p_n)
    def zS(self, z):
        w = z * z
        tot = self.A0
        cn, p = self.cn, self.p
        for n in range(1, self.N + 1):
            tot = tot + cn[n] / (w - p[n])
        return tot

    def S(self, z):
        return self.zS(z) / z

    def S_d1(self, z):
        """S'(z) = - sum_j xi_j / (z - t_j)^2."""
        tot = -self.xi[0] / (z * z)
        for n in range(1, self.N + 1):
            a = z - self.t[n]
            b = z + self.t[n]
            tot = tot - self.xi[n] * (1 / (a * a) + 1 / (b * b))
        return tot

    def S_d2(self, z):
        """S''(z) = 2 sum_j xi_j / (z - t_j)^3."""
        tot = self.xi[0] / (z * z * z)
        for n in range(1, self.N + 1):
            a = z - self.t[n]
            b = z + self.t[n]
            tot = tot + self.xi[n] * (1 / (a * a * a) + 1 / (b * b * b))
        return 2 * tot

    def F(self, z):
        return self.pref * (z * self.L / 2).sin() * self.S(z)

    def F_d1(self, z):
        h = z * self.L / 2
        s, co = h.sin_cos()
        return self.pref * (self.L / 2 * co * self.S(z) + s * self.S_d1(z))

    def F_d1_d2_at_zero(self, z):
        """F' and F'' at a zero of S (the terms with S itself are dropped)."""
        h = z * self.L / 2
        s, co = h.sin_cos()
        s1 = self.S_d1(z)
        s2 = self.S_d2(z)
        return self.pref * s * s1, self.pref * (self.L * co * s1 + s * s2)

    def I_closed(self, z):
        """I(z) = sum_j xi_j^2 z^2 / (z^2 - t_j^2)   (closed form of -z^2 <xi, eta_z>)."""
        w = z * z
        tot = self.xi[0] * self.xi[0]
        for n in range(1, self.N + 1):
            tot = tot + 2 * self.xi[n] * self.xi[n] * w / (w - self.p[n])
        return tot

    def mean_t2(self):
        return 2 * sum((self.xi[n] * self.xi[n] * self.p[n] for n in range(1, self.N + 1)), arb(0))

    def newton_zero(self, z0, steps: int = 200):
        """Zero of S near z0 by Newton steps on z S(z), in midpoint arithmetic."""
        z = arb(arb(z0).mid())
        tiny = arb(2) ** (-(self.prec - 40))
        for _ in range(steps):
            f = self.zS(z)
            # derivative of z S(z) with respect to z:  sum_n c_n * (-2 z) / (z^2 - p_n)^2
            w = z * z
            df = arb(0)
            for n in range(1, self.N + 1):
                a = w - self.p[n]
                df = df - self.cn[n] / (a * a)
            df = df * 2 * z
            step = f / df
            z = arb((z - step).mid())
            if abs(arb(step.mid())) < abs(z) * tiny:
                break
        return z


def true_zeros(count: int):
    """First `count` zeta zeros at the current precision (Arb balls with proven radius)."""
    return [z.imag for z in acb.zeta_zeros(1, count)]


def count_below(height: float) -> int:
    """Number of zeta zeros below a height (from the stored double-precision table)."""
    from zv.zeros import load_zeros_float
    import numpy as np
    return int((np.asarray(load_zeros_float(100000)) < height).sum())


# ----------------------------------------------------------------------------------------
# zeros of S by a scan (used where the library routine ccm_zeros is too slow)
# ----------------------------------------------------------------------------------------
def scan_zeros(c: int, N: int, top: float, step: float = 0.01, file_prec: int | None = None):
    """All positive zeros of S below `top`, and the number of all positive zeros of S.

    z S(z) = A0 + sum_n c_n / (z^2 - t_n^2) has exactly N positive zeros (its numerator is a
    polynomial of degree N in z^2). Between two neighbouring ring points the sign of S is
    followed on a grid (the signs next to the two poles are known from the signs of xi_n), so
    every zero is bracketed; above the last ring point a logarithmic grid is used. If the count
    of sign changes is N, no zero was missed. Each bracket below `top` is then refined: bisection
    at a reduced precision, Newton steps at the full precision, and a last check in ball
    arithmetic that S changes sign inside the returned ball.

    Returns (list of Arb balls: the zeros below `top` and, as the last entry, the largest zero
    of S; total number of sign changes found).
    """
    G0 = Ground(c, N, file_prec=file_prec)
    full = G0.prec
    low = int(G0.eps_log2) + 200
    Gl = Ground(c, N, prec=low, file_prec=file_prec)        # sets the precision to `low`

    def sgn(t):
        v = Gl.zS(arb(t))
        if v > 0:
            return 1
        if v < 0:
            return -1
        raise ValueError("sign of S not resolved at t = %r" % t)

    tn = [float(x) for x in Gl.t]
    sx = [1 if x > 0 else -1 for x in Gl.xi]
    brackets = []
    # between the poles t_j and t_{j+1}; z S(z) has the sign of xi_j just right of t_j (j >= 1),
    # and the sign of -xi_{j+1} just left of t_{j+1}.  Right of 0, z S(z) is finite: start at a tiny t.
    for j in range(N):
        a, b = tn[j], tn[j + 1]
        m = max(4, int((b - a) / step))
        pts = [a + (b - a) * (i + 0.5) / m for i in range(m)]
        sg = [sgn(t) for t in pts]
        left = sgn(a + (b - a) * 1e-9) if j == 0 else sx[j]
        right = -sx[j + 1]
        pts = [a + (b - a) * 1e-12] + pts + [b - (b - a) * 1e-12]
        sg = [left] + sg + [right]
        for i in range(len(pts) - 1):
            if sg[i] != sg[i + 1]:
                brackets.append((pts[i], pts[i + 1]))
    # above the last pole: sign of xi_N just right of it, sign of A0 at infinity
    u0, u1 = math.log(tn[N]), math.log(1e13)
    m = 30000
    pts = [math.exp(u0 + (u1 - u0) * (i + 0.5) / m) for i in range(m)]
    sg = [sx[N]] + [sgn(t) for t in pts] + [1 if Gl.A0 > 0 else -1]
    pts = [tn[N] * (1 + 1e-12)] + pts + [1e14]
    for i in range(len(pts) - 1):
        if sg[i] != sg[i + 1]:
            brackets.append((pts[i], pts[i + 1]))
    total = len(brackets)

    def g_dg(Gx, z):
        w = z * z
        f = Gx.A0
        df = arb(0)
        for n in range(1, N + 1):
            inv = 1 / (w - Gx.p[n])
            f = f + Gx.cn[n] * inv
            df = df - Gx.cn[n] * inv * inv
        return f, df * 2 * z

    out = []
    for a, b in brackets:
        if a > top and (a, b) != brackets[-1]:       # the last zero of S is always refined
            continue
        ctx.prec = low
        lo, hi = arb(a), arb(b)
        s_lo = 1 if Gl.zS(lo) > 0 else -1
        for _ in range(40):
            mid = arb(((lo + hi) / 2).mid())
            v = Gl.zS(mid)
            if (v > 0) == (s_lo > 0):
                lo = mid
            else:
                hi = mid
        ctx.prec = full
        z = arb(((lo + hi) / 2).mid())
        tiny = arb(2) ** (-(full - 30))
        for _ in range(60):
            f, df = g_dg(G0, z)
            st = f / df
            z = arb((z - st).mid())
            sm = abs(arb(st.mid()))
            if sm < abs(z) * tiny or not (sm > st.rad()):
                break
        if not (z > arb(a) and z < arb(b)):
            raise ValueError("Newton left the bracket (%r, %r)" % (a, b))
        f, df = g_dg(G0, z)
        r = arb((f / df).abs_upper()) * 4 + abs(z) * arb(2) ** (-(full - 20))
        fl, _ = g_dg(G0, z - r)
        fr, _ = g_dg(G0, z + r)
        if not ((fl > 0 and fr < 0) or (fl < 0 and fr > 0)):
            raise ValueError("no sign change inside the final ball near %s" % z.str(15))
        out.append(z + arb(0, r.abs_upper()))
    ctx.prec = full
    return out, total
