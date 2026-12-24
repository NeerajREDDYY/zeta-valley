"""Experiment 22 (phase 2, digs 3 and 4): the Connes system as one landscape, and as a laser cavity.

Claim to test. For waves confined to a box of length L = ln c, the whole Weil form is
    energy(f) = (1 / 2 pi) * integral over t of V_c(t) |fhat(t)|^2 ,
with ONE real landscape on the height axis, built from the primes below c only:
    V_c(t) = Re psi(1/4 + i t/2) - ln pi                     (smooth background, grows like ln t)
             + P_c(t)                                         (the "pole" part, see below)
             - 2 sum over prime powers k < c of (ln p / sqrt k) cos(t ln k)     (the primes)
    P_c(t) = Fourier transform of 2 cosh(x/2) on -L < x < L.
In operator words: H = (box) x (multiply by V_c in the Fourier plane) x (box).

  A. Check the claim against the certified matrix of experiment 3 (random smooth box states).
  B. An independent third implementation: put the box on a grid, build H from V_c with a fast
     Fourier transform (double precision, no closed forms from the paper), find its lowest
     state and read off the dark lines. Do the zeta zeros come out?
  C. The landscape itself: V_c for c = 13 (what the system uses) and the same formula with
     many primes (peaks at the zeros). The valley is blurry; the wave in it is sharp.
  D. A device. "Box" is a slit, "multiply by a function of t" is a mask in the Fourier plane of
     a lens: together a laser cavity with a slit and a mask. Its round trip is
     (slit)(mask T)(slit) with T(t) = 1 - e (V_c(t) - V_min). Simulate: start from noise,
     K round trips. Where are the dips of the output, how deep, and what do mask errors do?

    PYTHONPATH=src .venv/bin/python experiments/exp22_landscape_laser.py

Time: a few minutes. Outputs go to results/exp22/.
"""

from __future__ import annotations

import json
import math

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh, toeplitz
from scipy.special import digamma

from zv import RESULTS
from zv import ccm
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp22"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8e5bd0"


def prime_power_weights(c):
    """(ln k, ln p / sqrt k) for the prime powers k < c."""
    out = []
    for n in range(2, int(math.ceil(c))):
        if n >= c:
            break
        m, p = n, None
        for q in range(2, n + 1):
            if m % q == 0:
                p = q
                while m % q == 0:
                    m //= q
                break
        if m == 1:
            out.append((math.log(n), math.log(p) / math.sqrt(n)))
    return out


def background(t):
    return digamma(0.25 + 0.5j * np.asarray(t, dtype=float)).real - math.log(math.pi)


def pole_part(t, L):
    """Fourier transform of 2 cosh(x/2) restricted to |x| < L."""
    t = np.asarray(t, dtype=float)
    a = (np.exp(L * (0.5 + 1j * t)) - np.exp(-L * (0.5 + 1j * t))) / (0.5 + 1j * t)
    b = (np.exp(L * (-0.5 + 1j * t)) - np.exp(-L * (-0.5 + 1j * t))) / (-0.5 + 1j * t)
    return (a + b).real


def landscape(t, c, primes_up_to=None, with_pole=True):
    L = math.log(c)
    v = background(t)
    if with_pole:
        v = v + pole_part(t, L)
    for s, w in prime_power_weights(primes_up_to if primes_up_to else c):
        v = v - 2 * w * np.cos(np.asarray(t) * s)
    return v


def box_fourier(x, tn, L, t):
    """fhat(t) for f = sum_n x_n L^-1/2 exp(i t_n y) on 0 < y < L."""
    th = tn[None, :] - t[:, None]
    return (x[None, :] * math.sqrt(L) * np.exp(1j * th * L / 2) * np.sinc(th * L / (2 * np.pi))).sum(1)


def dips(t, logb, zeros, lo, hi, tol=0.05, depth=1.0):
    """Local minima of the log brightness that lie at least `depth` decades below both
    neighbouring maxima."""
    idx = [i for i in range(1, len(t) - 1) if lo < t[i] < hi and logb[i] < logb[i - 1] and logb[i] <= logb[i + 1]]
    keep = []
    for i in idx:
        j = i
        while j > 0 and logb[j - 1] >= logb[j]:
            j -= 1
        k = i
        while k < len(t) - 1 and logb[k + 1] >= logb[k]:
            k += 1
        d = min(logb[j], logb[k]) - logb[i]
        if d >= depth:
            keep.append((float(t[i]), float(d)))
    zs = [z for z in zeros if lo < z < hi]
    hit = [z for z in zs if any(abs(z - a) < tol for a, _ in keep)]
    wrong = [a for a, _ in keep if not any(abs(z - a) < tol for z in zs)]
    err = [min(abs(z - a) for a, _ in keep) for z in hit] if keep else []
    return {"dips": len(keep), "true_zeros_in_range": len(zs), "dips_at_true_zeros": len(hit),
            "dips_elsewhere": [round(a, 3) for a in wrong], "largest_position_error": max(err) if err else None,
            "median_depth_decades_at_true_zeros": float(np.median([d for a, d in keep if any(abs(z - a) < tol for z in zs)])) if hit else None}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    c = 13
    L = math.log(c)
    zeros = load_zeros_float(2000)
    result = {"cutoff": c}

    # ---- A. the claim against the certified matrix
    N = 12
    with ccm.working_precision(256):
        M = ccm.weil_matrix(c, N)
        A = np.array([[float(M[i, j].mid()) for j in range(2 * N + 1)] for i in range(2 * N + 1)])
    tn = 2 * np.pi * np.arange(-N, N + 1) / L
    rng = np.random.default_rng(3)
    t = np.arange(-6000.0, 6000.0, 0.004)
    V = landscape(t, c)
    checks = []
    for trial in range(5):
        # smooth box states: (low trigonometric polynomial) x sin^4(pi y / L), exactly in the ring basis
        low = np.zeros(2 * N + 1, dtype=complex)
        low[N - 4:N + 5] = rng.normal(size=9) + 1j * rng.normal(size=9)
        win = np.zeros(5, dtype=complex)
        win[:] = np.array([1, -4, 6, -4, 1]) / 16.0            # sin^4 = (e^{i a} - e^{-i a})^4 / 16
        x = np.convolve(low, win, mode="same")
        direct = float((x.conj() @ A @ x).real)
        fh = box_fourier(x, tn, L, t)
        dual = float(np.trapezoid(V * np.abs(fh) ** 2, t) / (2 * np.pi))
        checks.append({"matrix": direct, "landscape": dual, "relative_difference": abs(direct - dual) / abs(direct)})
    result["A_claim_check"] = checks
    print("A. energy from the certified matrix against energy from the landscape V_c (5 random smooth states):")
    for ch in checks:
        print("     %.9f   %.9f   relative difference %.1e" % (ch["matrix"], ch["landscape"], ch["relative_difference"]))

    # ---- B. independent grid implementation
    n = 2 ** 17
    dy = L / 400.0                       # 400 grid points in the box
    m = 400
    tg = 2 * np.pi * np.fft.fftfreq(n, d=dy)
    Vg = landscape(tg, c)
    kern = np.fft.ifft(Vg).real          # V is even, so the kernel is real and even
    H = toeplitz(kern[:m])
    w, U = eigh(H)
    result["B_grid"] = {"points_in_box": m, "t_max": float(np.abs(tg).max()),
                        "lowest_eigenvalues": [float(v) for v in w[:12]]}
    print("B. grid model (%d points in the box, heights up to %.0f): lowest eigenvalues" % (m, np.abs(tg).max()))
    print("     " + "  ".join("%.2e" % v for v in w[:10]))
    yb = (np.arange(m) - (m - 1) / 2) * dy
    tf = np.arange(0.5, 80.0, 0.002)
    phase = np.exp(-1j * tf[:, None] * yb[None, :])

    def brightness(vec):
        f = phase @ vec
        b = np.abs(f) ** 2
        return np.log10(b / b[0] + 1e-300)

    b0 = brightness(U[:, 0])
    info0 = dips(tf, b0, zeros, 5, 45)
    result["B_grid"]["ground_state_dips_5_to_45"] = info0
    print("     ground state, heights 5 to 45:", info0)

    # ---- D. the cavity: (slit)(mask)(slit), mask T = 1 - e (V - Vmin), K round trips from noise
    vmin, vmax = float(Vg.min()), float(Vg.max())
    eps = 0.9 / (vmax - vmin)
    T_eig = 1 - eps * (w - vmin)         # eigenvalues of the round trip; eigenvectors are those of H
    cavity = {"mask_min_transmission": 0.1, "eps": eps, "V_min": vmin, "V_max": vmax, "runs": []}
    rng = np.random.default_rng(11)
    profiles = {}
    for K in (10**2, 10**3, 10**4, 10**5, 10**6, 10**8):
        res = []
        for trial in range(6):
            a = rng.normal(size=m) + 1j * rng.normal(size=m)
            coef = (U.T @ a) * np.exp(K * np.log(np.clip(T_eig / T_eig.max(), 1e-300, None)))
            field = U @ coef
            b = brightness(field)
            if trial == 0:
                profiles[K] = b
            res.append(dips(tf, b, zeros, 5, 45))
        cavity["runs"].append({"round_trips": K, "trials": res})
        print("D. %9d round trips: dips at true zeros (of %d) per trial: %s | dips elsewhere: %s | median depth (decades): %s" % (
            K, res[0]["true_zeros_in_range"], [r["dips_at_true_zeros"] for r in res], [len(r["dips_elsewhere"]) for r in res],
            ["%.1f" % r["median_depth_decades_at_true_zeros"] if r["median_depth_decades_at_true_zeros"] else "-" for r in res]))

    # mask errors: every mask pixel wrong by a random relative amount eta (white), or a smooth ripple
    noise_rows = []
    for eta in (1e-2, 1e-3, 1e-4, 1e-6):
        for kind in ("pixel", "ripple"):
            rows = []
            for trial in range(4):
                Tm = 1 - eps * (Vg - vmin)
                if kind == "pixel":
                    g = rng.normal(size=n)
                    g = 0.5 * (g + g[(-np.arange(n)) % n])          # keep the mask even in t
                    Tn = Tm * (1 + eta * g)
                else:
                    ph = rng.uniform(0, 2 * np.pi, size=6)
                    fr = rng.uniform(0.2, 3.0, size=6)
                    Tn = Tm * (1 + eta * sum(np.cos(f * np.abs(tg) + p) for f, p in zip(fr, ph)) / math.sqrt(3))
                Hn = toeplitz(np.fft.ifft(Tn).real[:m])
                wn, Un = eigh(-Hn)                                  # largest transmission first
                a = rng.normal(size=m) + 1j * rng.normal(size=m)
                Kq = 10**6
                tt = -wn
                coef = (Un.T @ a) * np.exp(Kq * np.log(np.clip(tt / tt.max(), 1e-300, None)))
                rows.append(dips(tf, brightness(Un @ coef), zeros, 5, 45))
            noise_rows.append({"eta": eta, "kind": kind, "trials": rows})
            print("D. mask error %.0e (%s), 1e6 round trips: dips at true zeros %s, elsewhere %s, largest position error %s" % (
                eta, kind, [r["dips_at_true_zeros"] for r in rows], [len(r["dips_elsewhere"]) for r in rows],
                ["%.3f" % r["largest_position_error"] if r["largest_position_error"] is not None else "-" for r in rows]))
    cavity["mask_errors"] = noise_rows
    result["D_cavity"] = cavity
    (OUT / "summary.json").write_text(json.dumps(result, indent=1))

    # ---- figure
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    tp = np.arange(0.0, 60.0, 0.01)
    ax[0].plot(tp, landscape(tp, c), color=BLUE, lw=1.8, label="the landscape the system uses (primes below 13)")
    big = landscape(tp, 3000.0, with_pole=True)
    ax[0].plot(tp, big / 6.0, color=ORANGE, lw=1.0, alpha=0.9, label="same formula, primes below 3000 (scaled down 6 times)")
    for z in zeros[zeros < 60]:
        ax[0].axvline(z, color=TEXT_2, lw=0.4, ls=":")
    ax[0].set_ylim(-12, 14)
    ax[0].set_xlabel("height t (dotted: zeta zeros)")
    ax[0].set_ylabel("V(t)")
    ax[0].set_title("One landscape made from primes", loc="left", fontsize=12)
    ax[0].legend(frameon=False, fontsize=8.5, loc="upper right")
    ax[0].grid(True, color=GRID, lw=0.6)

    ax[1].plot(tf, b0, color=BLUE, lw=1.4, label="lowest state of the grid model")
    for z in zeros[zeros < 60]:
        ax[1].axvline(z, color=TEXT_2, lw=0.4, ls=":")
    ax[1].set_xlim(0, 60)
    ax[1].set_ylim(-32, 1)
    ax[1].set_xlabel("height t (dotted: zeta zeros)")
    ax[1].set_ylabel("brightness (powers of ten)")
    ax[1].set_title("Third implementation: box + landscape on a grid", loc="left", fontsize=12)
    ax[1].legend(frameon=False, fontsize=9, loc="upper right")
    ax[1].grid(True, color=GRID, lw=0.6)

    for K, col in zip((10**2, 10**4, 10**6), (TEXT_2, PURPLE, ORANGE)):
        ax[2].plot(tf, profiles[K], color=col, lw=1.3, label="after %s round trips" % ("{:,}".format(K)))
    for z in zeros[zeros < 60]:
        ax[2].axvline(z, color=TEXT_2, lw=0.4, ls=":")
    ax[2].set_xlim(0, 60)
    ax[2].set_ylim(-32, 1)
    ax[2].set_xlabel("height t (dotted: zeta zeros)")
    ax[2].set_ylabel("brightness (powers of ten)")
    ax[2].set_title("Simulated cavity with a slit and a prime mask", loc="left", fontsize=12)
    ax[2].legend(frameon=False, fontsize=9, loc="upper right")
    ax[2].grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_landscape_laser.png", dpi=150)


if __name__ == "__main__":
    main()
