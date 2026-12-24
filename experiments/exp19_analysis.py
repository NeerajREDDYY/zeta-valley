"""Experiment 19, part 2: what is the Connes object in the limit, and where does uncertainty enter?

Reads the ground states stored by exp19_runs.py and tests four statements.

  A. The prime-built bump xi_c tends to Riemann's classical bump
         Phi(u) = 2 sum_n (2 pi^2 n^4 e^(9u/2) - 3 pi n^2 e^(5u/2)) exp(-pi n^2 e^(2u)),
     the function whose spectrum (Fourier transform) is Riemann's Xi(t). Measured through
         G_j = [(-1)^j xi_j / xi_0] / [Xi(t_j) / Xi(0)],   t_j = 2 pi j / L,
     which is 1 for every j if the bump is exactly Phi.
  B. G is close to exp(b t^2 / (16 pi c)) with b near 1: the bump is Phi, slightly sharpened.
  C. The smallest eigenvalue falls like K c^k exp(-4 pi c). The factor exp(-4 pi c) = exp(-2a)
     with a = 2 pi c is the "leakage" that the uncertainty principle allows a function that is
     squeezed in position and in momentum at the same time (prolate functions).
  D. The matrix size rule N* = 2 c ln c of experiment 17: how many ring modes are needed
     before the neglected part of the eigenvector is smaller than the eigenvalue?

    PYTHONPATH=src .venv/bin/python experiments/exp19_analysis.py

Time: a few minutes. Outputs go to results/exp19/.
"""

from __future__ import annotations

import json
import math
import re

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import mpmath as mp
import numpy as np
from flint import acb, arb, ctx

from zv import RESULTS

OUT = RESULTS / "exp19"
RUNS = OUT / "runs"
mp.mp.dps = 70
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
COLORS = ["#257de0", "#f47230", "#00b894", "#8e5bd0", "#d64f7a", "#c9a300", "#3b3b3b"]


def Xi(t):
    """Riemann's Xi(t) = xi(1/2 + i t), real for real t. Returns an mpf."""
    old = ctx.prec
    ctx.prec = 400 + int(1.2 * abs(float(t)))
    try:
        s = acb(arb("0.5"), arb(mp.nstr(t, 60)))
        val = s * (s - 1) / 2 * (-(s / 2) * arb.pi().log()).exp() * (s / 2).gamma() * s.zeta()
        return mp.mpf(val.real.mid().str(60, radius=False))
    finally:
        ctx.prec = old


def Phi(u):
    u = mp.mpf(u)
    tot = mp.mpf(0)
    for n in range(1, 30):
        term = (2 * mp.pi**2 * n**4 * mp.exp(9 * u / 2) - 3 * mp.pi * n**2 * mp.exp(5 * u / 2)) \
            * mp.exp(-mp.pi * n * n * mp.exp(2 * u))
        tot += term
        if abs(term) < mp.mpf(10) ** (-80) * abs(tot):
            break
    return 2 * tot


def load_runs():
    runs = {}
    for path in sorted(RUNS.glob("c*_N*.json")):
        c, N = map(int, re.match(r"c(\d+)_N(\d+)", path.stem).groups())
        d = json.loads(path.read_text())
        d["xi"] = [mp.mpf(x) for x in d["xi"]]
        d["L"] = mp.mpf(d["L"])
        d["eps"] = mp.mpf(d["smallest_eigenvalue"])
        runs.setdefault(c, {})[N] = d
    return runs


def bump(xi, L, y):
    """xi(y) on the segment 0..L (float arithmetic is enough near the centre)."""
    x = np.array([float(v) for v in xi])
    n = np.arange(1, len(x))
    return x[0] + 2 * (x[1:][None, :] * np.cos(2 * np.pi * n[None, :] * y[:, None] / float(L))).sum(1)


def half_width(u, v):
    v = v / v.max()
    above = u[v >= 0.5]
    return float(above.max() - above.min())


def xihat(xi, L, t):
    """Spectrum of the bump at height t (up to a constant factor)."""
    t = mp.mpf(t)
    tot = xi[0] / t
    for n in range(1, len(xi)):
        tn = 2 * mp.pi * n / L
        tot += xi[n] * 2 * t / (t * t - tn * tn)
    return mp.sin(t * L / 2) * tot


def main():
    runs = load_runs()
    Xi0 = Xi(mp.mpf(0))
    report = []
    curves = {}
    for c in sorted(runs):
        sizes = sorted(runs[c])
        big = runs[c][sizes[-1]]
        xi, L, eps, N = big["xi"], big["L"], big["eps"], sizes[-1]
        # A, B: compare the eigenvector with samples of Xi
        tmax = 14.0 * c
        jmax = min(N, int(tmax * float(L) / (2 * math.pi)))
        ts, lnG = [], []
        for j in range(1, jmax + 1):
            t = 2 * mp.pi * j / L
            g = ((-1) ** j * xi[j] / xi[0]) / (Xi(t) / Xi0)
            ts.append(float(t))
            lnG.append(float(mp.log(g)) if g > 0 else float("nan"))
        ts, lnG = np.array(ts), np.array(lnG)
        x = ts**2 / (16 * math.pi * c)
        b_low = lnG[0] / x[0]
        ok = np.isfinite(lnG)
        dev = np.abs(lnG / x / b_low - 1)
        bad = np.where(~ok | (dev > 0.10))[0]
        t_break = float(ts[bad[0]]) if len(bad) else float("nan")
        curves[c] = (x, lnG)
        # D: how many modes until the neglected part is below the eigenvalue?
        sq = [v * v for v in xi]
        norm = sq[0] + 2 * sum(sq[1:])
        tail = mp.mpf(0)
        m_eps = None
        for j in range(N, 0, -1):
            tail += 2 * sq[j]
            if tail / norm > eps:
                m_eps = j
                break
        # N dependence of the eigenvalue
        eps_small = runs[c][sizes[0]]["eps"] if len(sizes) > 1 else None
        # bump width
        u = np.linspace(-0.6, 0.6, 4801)
        fw = half_width(u, bump(xi, L, u + float(L) / 2))
        a = 2 * math.pi * c
        # Fuchs's leading term for delta_n = 1 - |chi_n| = (1 - lambda_n) / 2 (see writeup/novelty_exp19.md)
        leak = {n: float(mp.log10(2 * mp.sqrt(mp.pi) * mp.mpf(8) ** n * mp.mpf(a) ** (n + 0.5)
                                  * mp.exp(-2 * mp.mpf(a)) / mp.factorial(n))) for n in range(0, 8)}
        # is ln G a straight line in x = t^2/(16 pi c), or does it bend? fit b x + q x^2 for x < 4
        sel = ok & (x < 4)
        A = np.vstack([x[sel], x[sel] ** 2]).T
        b_fit, q_fit = np.linalg.lstsq(A, lnG[sel], rcond=None)[0]
        report.append({
            "cutoff": c, "N": N, "other_N": sizes[:-1], "L": float(L),
            "eps_log10": float(mp.log10(eps)),
            "eps_ratio_smallN_over_bigN": float(eps_small / eps) if eps_small is not None else None,
            "ln_eps_plus_4pi_c": float(mp.log(eps) + 4 * mp.pi * c),
            "G_first_mode_minus_1": float(mp.expm1(mp.mpf(lnG[0]))),
            "b_low": float(b_low),
            "height_where_gaussian_form_is_off_by_10pct": t_break,
            "height_4pi_c": 4 * math.pi * c,
            "modes_until_tail_below_eps": m_eps,
            "height_of_that_mode": (2 * math.pi * m_eps / float(L)) if m_eps else None,
            "rule_2_c_ln_c": 2 * c * math.log(c),
            "bump_half_width": fw,
            "lnG_fit_linear": float(b_fit), "lnG_fit_quadratic": float(q_fit),
            "eps_over_delta4_leading_term": float(10 ** (float(mp.log10(eps)) - leak[4])),
            "log10_prolate_leakage_by_index": leak,
        })

    u = np.linspace(-0.6, 0.6, 4801)
    phi = np.array([float(Phi(v)) for v in u])
    fw_phi = half_width(u, phi)

    # C: power in front of exp(-4 pi c)
    cs = np.array([r["cutoff"] for r in report], float)
    yy = np.array([r["ln_eps_plus_4pi_c"] for r in report])
    k_fit, lnK = np.polyfit(np.log(cs), yy, 1) if len(cs) > 1 else (float("nan"), float("nan"))
    local = [float((yy[i + 1] - yy[i]) / (math.log(cs[i + 1]) - math.log(cs[i]))) for i in range(len(cs) - 1)]

    summary = {"riemann_bump_half_width": fw_phi, "power_k_fit": float(k_fit), "ln_K_fit": float(lnK),
               "local_powers": local, "per_cutoff": report}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))

    print("Riemann bump Phi: width at half height %.4f" % fw_phi)
    print("cut-off   N   bump width  G_1 - 1    b_low   Gauss form ok up to  (4 pi c)   modes for tail<eps  (2 c ln c)  log10 eps   eps(N small)/eps")
    for r in report:
        print("%5d  %5d   %.4f     %.3e  %.4f   %8.1f           %7.1f    %6s             %7.1f    %9.2f   %s" % (
            r["cutoff"], r["N"], r["bump_half_width"], r["G_first_mode_minus_1"], r["b_low"],
            r["height_where_gaussian_form_is_off_by_10pct"], r["height_4pi_c"],
            r["modes_until_tail_below_eps"], r["rule_2_c_ln_c"], r["eps_log10"],
            "%.3f" % r["eps_ratio_smallN_over_bigN"] if r["eps_ratio_smallN_over_bigN"] else "-"))
    print("eps ~ K c^k exp(-4 pi c): k = %.2f, ln K = %.2f; local k between neighbours: %s" % (
        k_fit, lnK, ", ".join("%.2f" % v for v in local)))
    print("eps divided by the leading term of delta_4 (published law: c^4.5 exp(-4 pi c)), and the bend of ln G:")
    for r in report:
        print("   c = %2d: eps/delta_4 = %.2f    ln G = %.4f x + %.5f x^2  (x = t^2/16 pi c, fitted for x < 4)" % (
            r["cutoff"], r["eps_over_delta4_leading_term"], r["lnG_fit_linear"], r["lnG_fit_quadratic"]))

    # figure
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT,
        "axes.labelcolor": TEXT_2, "axes.edgecolor": GRID, "xtick.color": TEXT_2,
        "ytick.color": TEXT_2, "xtick.major.size": 0, "ytick.major.size": 0,
        "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(2, 2, figsize=(13, 9))
    cl = sorted(runs)
    show = [cl[0], 13 if 13 in cl else cl[len(cl) // 2], cl[-1]]
    for c, col in zip(show, COLORS):
        d = runs[c][max(runs[c])]
        v = bump(d["xi"], d["L"], u + float(d["L"]) / 2)
        ax[0, 0].plot(u, v / v.max(), color=col, lw=2, label="built from primes below %d" % c)
    ax[0, 0].plot(u, phi / phi.max(), color=TEXT, lw=1.5, ls="--", label="Riemann's bump (1859)")
    ax[0, 0].set_xlabel("position (ln u)")
    ax[0, 0].set_ylabel("height (largest value = 1)")
    ax[0, 0].set_title("The bump built from primes tends to Riemann's bump", loc="left", fontsize=12)
    ax[0, 0].legend(frameon=False, fontsize=9)
    ax[0, 0].grid(True, color=GRID, lw=0.6)

    c0 = 13 if 13 in runs else cl[0]
    d = runs[c0][max(runs[c0])]
    tt = np.linspace(0.05, 60, 1500)
    f0 = xihat(d["xi"], d["L"], mp.mpf("1e-6"))
    spec = [float(mp.log10(abs(xihat(d["xi"], d["L"], t) / f0) + mp.mpf(10) ** -60)) for t in tt]
    xis = [float(mp.log10(abs(Xi(mp.mpf(float(t))) / Xi0) + mp.mpf(10) ** -60)) for t in tt]
    ax[0, 1].plot(tt, xis, color=COLORS[1], lw=4, alpha=0.45, label="spectrum of Riemann's bump")
    ax[0, 1].plot(tt, spec, color=COLORS[0], lw=1.3, label="spectrum of the bump from primes below %d" % c0)
    ax[0, 1].set_ylim(-26, 1)
    ax[0, 1].set_xlabel("frequency (height t)")
    ax[0, 1].set_ylabel("strength (powers of ten)")
    ax[0, 1].set_title("The zeros are the dark lines in the bump's spectrum", loc="left", fontsize=12)
    ax[0, 1].legend(frameon=False, fontsize=9, loc="upper right")
    ax[0, 1].grid(True, color=GRID, lw=0.6)

    for c, col in zip(cl, COLORS):
        x, lg = curves[c]
        keep = x < 6
        ax[1, 0].plot(x[keep], lg[keep], color=col, lw=2, label="cut-off %d" % c)
    ax[1, 0].plot([0, 6], [0, 6], color=TEXT, lw=1, ls="--", label="exp(t^2 / 16 pi c)")
    ax[1, 0].set_xlabel("t^2 / (16 pi c)")
    ax[1, 0].set_ylabel("ln of (prime bump spectrum / Riemann spectrum)")
    ax[1, 0].set_title("How the prime bump differs: one simple factor", loc="left", fontsize=12)
    ax[1, 0].legend(frameon=False, fontsize=9)
    ax[1, 0].grid(True, color=GRID, lw=0.6)

    ax[1, 1].plot(np.log(cs), yy, "o", color=COLORS[0], ms=7)
    if len(cs) > 1:
        ax[1, 1].plot(np.log(cs), k_fit * np.log(cs) + lnK, color=TEXT, lw=1, ls="--",
                      label="power %.2f" % k_fit)
        ax[1, 1].legend(frameon=False, fontsize=9)
    ax[1, 1].set_xticks(np.log(cs), ["%d" % v for v in cs])
    ax[1, 1].set_xlabel("cut-off c")
    ax[1, 1].set_ylabel("ln(smallest eigenvalue) + 4 pi c")
    ax[1, 1].set_title("The key number: exp(-4 pi c) times a power of c", loc="left", fontsize=12)
    ax[1, 1].grid(True, color=GRID, lw=0.6)

    fig.tight_layout()
    fig.savefig(OUT / "fig1_uncertainty.png", dpi=150)


if __name__ == "__main__":
    main()
