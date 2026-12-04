"""Shared helpers for the experiment 7b / 5d / 10b scripts (checks and corrections for the valley paper).

Nothing is computed on import. Wording follows the paper: "potential" (not valley),
"fluctuating part" W = V_N - V_s (not wiggle), "smoothed" (not blurred).

Run every script of this group from the project folder, for example

    PYTHONPATH=src:experiments NUMBA_NUM_THREADS=4 OMP_NUM_THREADS=4 .venv/bin/python experiments/exp7b_drift.py
"""

from __future__ import annotations

import json

import numpy as np
from numba import njit, prange

from zv import RESULTS, smooth

EXP7 = RESULTS / "exp7"
OUT7B = RESULTS / "exp7b"
OUT5D = RESULTS / "exp5d"
OUT10B = RESULTS / "exp10b"

# colours: categorical slots in fixed order (validated set), neutral inks
BLUE, ORANGE, AQUA, GRAY = "#257de0", "#f47230", "#00b894", "#8a8a8a"
TEXT, TEXT_2, GRID = "#191919", "#555555", "#e2e2e2"
COLOR = {"zeros": BLUE, "gue": ORANGE, "transplant": AQUA, "picket": GRAY}
NAME = {
    "zeros": "zeta zeros",
    "gue": "random-matrix levels",
    "transplant": "transplanted zeros",
    "picket": "evenly spaced levels",
}
LINESTYLE = {"zeros": "-", "gue": (0, (4, 1.5)), "transplant": (0, (1, 1)), "picket": (0, (3, 1, 1, 1))}
RAMP = ["#a9cdf6", "#84b9f3", "#6aabf1", "#519ced", "#338ced", "#257de0", "#1b64be", "#0f4a96", "#0a2f66"]


def style():
    """Matplotlib style for print: figures are made at their printed width (6.3 in), text 8 to 9 pt."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "font.family": "serif",
            "font.serif": ["Times New Roman", "Times", "DejaVu Serif"],
            "mathtext.fontset": "stix",
            "font.size": 9,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "text.color": TEXT,
            "axes.labelcolor": TEXT,
            "axes.edgecolor": TEXT_2,
            "axes.linewidth": 0.6,
            "xtick.color": TEXT_2,
            "ytick.color": TEXT_2,
            "xtick.major.size": 3,
            "ytick.major.size": 3,
            "xtick.minor.size": 1.5,
            "ytick.minor.size": 1.5,
            "axes.grid": True,
            "grid.color": GRID,
            "grid.linewidth": 0.5,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "lines.linewidth": 1.2,
            "legend.frameon": False,
            "axes.axisbelow": True,
            "savefig.dpi": 300,
            "savefig.bbox": "tight",
            "savefig.pad_inches": 0.04,
        }
    )
    return plt


def panel_label(ax, text, x=-0.02, y=1.04):
    ax.text(x, y, text, transform=ax.transAxes, ha="right", va="bottom", fontsize=9, fontweight="bold")


def legend_below(ax, ncol=3, y=-0.24, **kw):
    """Legend under the axes (never over the data)."""
    return ax.legend(loc="upper center", bbox_to_anchor=(0.5, y), ncol=ncol, handlelength=2.6, columnspacing=1.4, **kw)


def n_label(n: int) -> str:
    """N with a thousands separator, as in the paper: 500, 5,000, 50,000."""
    return f"{n:,}"


def rms(v) -> float:
    return float(np.sqrt(np.mean(np.asarray(v, dtype=float) ** 2)))


def have_valleys():
    """All stored large potentials as (kind, N, seed)."""
    out = []
    for f in sorted(EXP7.glob("valley_*.npz")):
        kind, N, seed = f.stem.split("_")[1:]
        out.append((kind, int(N), int(seed)))
    return sorted(out, key=lambda t: (t[0], t[2], t[1]))


def load(kind: str, N: int, seed: int):
    d = np.load(EXP7 / f"valley_{kind}_{N}_{seed}.npz")
    meta = json.loads(str(d["meta"]))
    return {"x": d["x"], "w": d["V"] - d["V_smooth"], "Vs": d["V_smooth"], "levels": d["levels"], "meta": meta}


def smooth_levels(n_levels: int) -> np.ndarray:
    """Smooth levels: N_s(E) = n - 1/2 with N_s of the paper (eq. 2)."""
    n = np.arange(1, n_levels + 1, dtype=float)
    E = 2 * np.pi * np.maximum(n, 2.0) / np.log(np.maximum(n, 3.0)) + 10.0
    for _ in range(80):
        E = E - (smooth.smooth_count(E) - (n - 0.5)) / (np.log(E / (2 * np.pi)) / (2 * np.pi))
    return E


def density(E):
    """rho(E) = N_s'(E)."""
    return np.log(np.asarray(E, dtype=float) / (2 * np.pi)) / (2 * np.pi)


@njit(cache=True, parallel=True)
def _first_order(E, delta, Vs, h, threads):
    npts = Vs.shape[0]
    M = E.shape[0]
    acc = np.zeros((threads, npts))
    for t in prange(threads):
        for j in range(t, M, threads):
            e = E[j]
            if Vs[0] >= e:
                continue
            amp = 2.0 * delta[j]
            base = np.pi * (j + 0.5)  # pi * N_s(E_n) = pi * (n - 1/2), n = j + 1
            k_prev = np.sqrt(e - Vs[0])
            phi = 0.0
            acc[t, 0] += amp * np.sin(base)
            for i in range(1, npts):
                v = Vs[i]
                if v >= e:
                    break
                k = np.sqrt(e - v)
                phi += 0.5 * (k_prev + k) * h
                acc[t, i] += amp * np.sin(base - 2.0 * phi)
                k_prev = k
    out = np.zeros(npts)
    for t in range(threads):
        out += acc[t]
    return out


def first_order_sum(delta, x, Vs, threads: int = 4):
    """First-order law (eq. 4 of the paper): W1(x) = sum_n 2 delta_n sin(theta_n(x)).

    theta_n(x) = pi (n - 1/2) - 2 * integral_0^x sqrt(E_n^s - V_s), for x inside the turning point of the
    smooth level E_n^s; the wave is absent outside. x must be a uniform grid starting at 0.
    """
    x = np.asarray(x, dtype=float)
    if abs(x[0]) > 1e-12:
        raise ValueError("grid must start at x = 0")
    E = smooth_levels(len(delta))
    return _first_order(E, np.asarray(delta, dtype=float), np.asarray(Vs, dtype=float), float(x[1] - x[0]), threads)


def share(model, target) -> float:
    """Share of the variance of target reproduced by model: 1 - sum (model - target)^2 / sum (target - mean)^2."""
    model, target = np.asarray(model, float), np.asarray(target, float)
    return float(1.0 - np.sum((model - target) ** 2) / np.sum((target - target.mean()) ** 2))


def mid_window(v):
    """The "central part" used for size and roughness: 0.1 to 0.5 of the turning point of the top level."""
    xt = v["meta"]["x_turn"]
    return (v["x"] >= 0.1 * xt) & (v["x"] < 0.5 * xt)


def shifts(v):
    """delta_n = level_n - smooth level_n (smooth level: N_s(E) = n - 1/2, eq. 2 of the paper)."""
    return v["levels"] - smooth_levels(len(v["levels"]))


def first_order_cached(kind: str, N: int, seed: int, v=None, threads: int = 4):
    """First-order sum W1 on the stored grid of the potential (kind, N, seed); cached in results/exp7b/first_order/."""
    path = OUT7B / "first_order" / f"W1_{kind}_{N}_{seed}.npy"
    if path.exists():
        return np.load(path)
    v = v or load(kind, N, seed)
    W1 = first_order_sum(shifts(v), v["x"], v["Vs"], threads)
    path.parent.mkdir(parents=True, exist_ok=True)
    np.save(path, W1.astype(np.float32))
    return np.load(path)


def dump(path, obj):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, indent=1))


class TravelTime:
    """tau(x, E) = integral from x to the turning point of dx / sqrt(E - V_s), from the closed form of x(V).

    This is d(theta)/dE for the phase theta(x, E) = 2 * integral_x^{x_t} sqrt(E - V_s) dx of the first-order law.
    At x = 0 it equals pi * rho(E). (Same quadrature as experiments/exp5c_prime_ridges.py.)
    """

    def __init__(self, top: float):
        a = np.linspace(0.05, np.sqrt(top - smooth.V0_LITERATURE) + 1.0, 400_000)  # a = sqrt(V - V0)
        self.V = smooth.V0_LITERATURE + a * a
        xs = smooth.x_of_V(self.V)
        self.dxdV = np.gradient(xs, self.V)
        nodes, weights = np.polynomial.legendre.leggauss(48)
        self.phi = 0.25 * np.pi * (nodes + 1.0)
        self.wphi = 0.25 * np.pi * weights

    def tau(self, V_here: float, q: np.ndarray) -> np.ndarray:
        """Travel time for local wavenumber q = 2 sqrt(E - V_here)."""
        # tau = q * integral_0^{pi/2} x'(V_here + (q^2/4) cos^2 phi) cos phi dphi
        V = V_here + 0.25 * q[:, None] ** 2 * np.cos(self.phi)[None, :] ** 2
        return q * np.sum(np.interp(V, self.V, self.dxdV) * (np.cos(self.phi) * self.wphi)[None, :], axis=1)
