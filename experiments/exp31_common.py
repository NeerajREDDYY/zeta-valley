"""Experiment 31, shared tools: the law of experiment 24 at larger cut-offs.

Notation (the same in all exp31 scripts and in writeup/exp31_report.md):

    c            cut-off, L = ln c, t_j = 2 pi j / L (the ring points), N = matrix size
    N*           2 c ln c, the size rule of the project; x = t / (4 pi c), so x_j = j / N*
    eps          lowest eigenvalue; xi = its eigenvector with UNIT norm (xi_0^2 + 2 sum xi_j^2 = 1)
    F(z)         2 L^(-1/2) sin(z L / 2) S(z),  S(z) = sum_j xi_j / (z - t_j);  F(t_j) = sqrt(L) (-1)^j xi_j
    Xi(t)        Riemann's function xi(1/2 + i t)
    G(t)         the factor: F(t)/F(0) = [Xi(t)/Xi(0)] G(t)
    the law (a)  ln G = c g(x) + f1(x) + (rest),
                 g(x)  = 2 pi (x arcsin x + sqrt(1 - x^2) - 1),
                 f1(x) = -(9/2) ln cos(p/2) - (1/2) ln cos p,  sin p = x
    the law (b)  z_k - gamma_k = K eps exp(-2 c g - 2 f1) C_k / (gamma_k Xi'(gamma_k)^2),  K -> 0.31975
    the law (c)  eps = rho delta_4,  delta_4 = (2^14 sqrt2 pi^5 / 3) c^4.5 exp(-4 pi c)   (large-c form)

All files of this experiment go to results/exp31/. Ground states are only READ from the folders of
the earlier experiments (exp19, exp24 helper, exp25, exp28); nothing there is changed.
"""
from __future__ import annotations

import json
import math
import re
import resource

from flint import acb, acb_series, arb, ctx

from zv import RESULTS

OUT = RESULTS / "exp31"
RUNS = OUT / "runs"
HELPER = RESULTS / "exp24" / "theory_helper"
K_LIMIT_QUOTED = 0.31975        # 16 K2 of experiment 24 (re-computed in exp31_factor.py)


# ----------------------------------------------------------------------------------------
# the closed forms
# ----------------------------------------------------------------------------------------
def g_closed(x: float) -> float:
    return 2 * math.pi * (x * math.asin(x) + math.sqrt(1 - x * x) - 1)


def f1_closed(x: float) -> float:
    p = math.asin(x)
    return -4.5 * math.log(math.cos(p / 2)) - 0.5 * math.log(math.cos(p))


def n_star(c: float) -> float:
    return 2 * c * math.log(c)


def ln_delta4_large_c(c: float) -> float:
    """ln of (2^14 sqrt2 pi^5 / 3) c^4.5 exp(-4 pi c)."""
    return math.log(2 ** 14 * math.sqrt(2) * math.pi ** 5 / 3) + 4.5 * math.log(c) - 4 * math.pi * c


def peak_gb() -> float:
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9


# ----------------------------------------------------------------------------------------
# Riemann's function (python-flint, used as a high-precision calculator)
# ----------------------------------------------------------------------------------------
def _xi_complex(s: acb) -> acb:
    return s * (s - 1) / 2 * (-(s / 2) * arb.pi().log()).exp() * (s / 2).gamma() * s.zeta()


def ln_abs_Xi(t, prec: int = 256) -> float:
    """ln |Xi(t)| for a real height t (float, string or arb)."""
    old = ctx.prec
    ctx.prec = prec
    try:
        v = _xi_complex(acb(arb("0.5"), arb(t))).real
        return float(abs(v).log().mid())
    finally:
        ctx.prec = old


def ln_abs_Xi_prime_at_zero(k: int, prec: int = 256):
    """(gamma_k as a float, ln |Xi'(gamma_k)|) at the k-th zeta zero.
    |Xi'(gamma)| = | rho (rho - 1)/2 pi^(-rho/2) Gamma(rho/2) zeta'(rho) |, rho = 1/2 + i gamma."""
    old = ctx.prec
    ctx.prec = prec
    try:
        rho = acb.zeta_zero(k)
        dz = acb_series([rho, 1], prec=2).zeta()[1]
        v = rho * (rho - 1) / 2 * (-(rho / 2) * arb.pi().log()).exp() * (rho / 2).gamma() * dz
        return float(rho.imag.mid()), float(abs(v).log().mid())
    finally:
        ctx.prec = old


def xi_prime_table(kmax: int):
    """ln |Xi'(gamma_k)| for k = 1..kmax, kept in results/exp31/runs/xi_prime_table.json."""
    path = RUNS / "xi_prime_table.json"
    tab = json.load(open(path)) if path.exists() else {"gamma": [], "ln_abs_Xi_prime": []}
    have = len(tab["gamma"])
    if have < kmax:
        for k in range(have + 1, kmax + 1):
            gk, lv = ln_abs_Xi_prime_at_zero(k)
            tab["gamma"].append(gk)
            tab["ln_abs_Xi_prime"].append(lv)
        RUNS.mkdir(parents=True, exist_ok=True)
        path.write_text(json.dumps(tab))
    return tab["gamma"][:kmax], tab["ln_abs_Xi_prime"][:kmax]


# ----------------------------------------------------------------------------------------
# the stored ground states (read only)
# ----------------------------------------------------------------------------------------
def ground_file(c: int, N: int):
    """(path, kind) of a stored ground state for (c, N), or None. Order: this experiment (files
    gs_c<c>_N<N>.json, written by exp31_ground.py in the format of experiment 28), exp28 (all digits),
    exp25, exp19, the theory helper of exp24."""
    cand = [
        (RUNS / ("gs_c%d_N%d.json" % (c, N)), "exp28"),
        (RESULTS / "exp28" / "runs" / ("gs_c%d_N%d.json" % (c, N)), "exp28"),
        (RESULTS / "exp25" / "runs" / ("c%d_N%d.json" % (c, N)), "raw"),
        (RESULTS / "exp19" / "runs" / ("c%d_N%d.json" % (c, N)), "raw"),
        (HELPER / ("extraN_c%d_N%d.json" % (c, N)), "raw"),
    ]
    for path, kind in cand:
        if path.exists():
            return path, kind
    return None


def all_ground_files():
    """Every (c, N) for which some folder has a ground state."""
    found = set()
    for folder, pat in ((RUNS, "gs_c*_N*.json"), (RESULTS / "exp28" / "runs", "gs_c*_N*.json"),
                        (RESULTS / "exp25" / "runs", "c*_N*.json"), (RESULTS / "exp19" / "runs", "c*_N*.json"),
                        (HELPER, "extraN_c*_N*.json")):
        for p in folder.glob(pat):
            m = re.search(r"c(\d+)_N(\d+)(\.json)$", p.name)
            if m:
                found.add((int(m.group(1)), int(m.group(2))))
    return sorted(found)


def load_ground(c: int, N: int, prec: int | None = None):
    """The ground state of (c, N) with unit norm, as arb numbers at `prec` bits.

    Returns a dict: c, N, L, eps, xi (list, unit norm), digits (decimal digits in the file),
    file_prec_bits, xi_max_radius (error bound of the stored vector, if the file has one), path.
    Leaves ctx.prec at the precision used.
    """
    hit = ground_file(c, N)
    if hit is None:
        raise FileNotFoundError("no ground state for c = %d, N = %d" % (c, N))
    path, kind = hit
    d = json.load(open(path))
    key = "xi_unit" if kind == "exp28" else "xi"
    digits = max(len(v.split("e")[0].replace("-", "").replace(".", "").lstrip("0")) for v in d[key][:3])
    if prec is None:
        prec = int(digits / 0.30103) + 64
    digits = d.get("source_digits") or digits        # a converted file: only the digits of its source count
    ctx.prec = prec
    xi = [arb(v) for v in d[key]]
    if len(xi) != N + 1:
        raise ValueError("%s: %d numbers, expected N + 1 = %d" % (path, len(xi), N + 1))
    nrm = (xi[0] * xi[0] + 2 * sum((v * v for v in xi[1:]), arb(0))).sqrt()
    if xi[0] < 0:
        nrm = -nrm
    xi = [v / nrm for v in xi]
    eps = arb(d["eps"] if kind == "exp28" else d["smallest_eigenvalue"])
    return {"c": c, "N": N, "L": arb(c).log(), "eps": eps, "xi": xi, "digits": digits,
            "file_prec_bits": d.get("prec_bits"), "xi_max_radius": d.get("xi_max_radius"),
            "path": str(path.relative_to(RESULTS.parent)), "seconds": d.get("seconds")}


def lnf(x: arb) -> float:
    """Natural logarithm of |x| as a float (x may be far below the double range)."""
    return float(abs(x).log().mid())
