"""Experiment 23 (phase 2, dig 4): what must a real device keep?

Experiment 22 simulated a cavity: light passes a slit (the box) and a mask in the Fourier plane
(the landscape made from the primes), again and again, and what survives is dark at the zeta
zeros. Here the same model is pushed until it breaks, one imperfection at a time.

  A. The energy ladder of the ideal system (how many states are "almost zero") and how many
     zeros the cavity shows when it does not wait for the single lowest state.
  B. Capacity: bigger slit = more primes = more zeros? Cut-offs 13, 30, 100, 300.
  C. Soft slit: the hard edge replaced by a smooth one.
  D. Mask with a finite range, and with coarse pixels.
  E. Slit a little too wide or too narrow for its mask.
  F. Primes missing from the mask, or extra primes in it.
  G. A mask that is not linear in the landscape (an absorbing mask, T = exp(-e V)).

Everything is in ordinary double precision, on a grid. Run:
  PYTHONPATH=src ./.venv/bin/python experiments/exp23_device_limits.py
"""
from __future__ import annotations

import json
import math
import time

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import eigh, toeplitz
from scipy.special import digamma

from zv import RESULTS
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp23"
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8e5bd0"
NFFT = 2 ** 17
TOL = 0.02          # a dip counts as "at a zero" if it is this close
ZEROS = load_zeros_float(2000)


def prime_powers(limit):
    """(k, ln k, ln p / sqrt k) for the prime powers k < limit."""
    out = []
    n = 2
    while n < limit:
        m, p = n, None
        for q in range(2, int(math.isqrt(n)) + 1):
            if m % q == 0:
                p = q
                while m % q == 0:
                    m //= q
                break
        if p is None:
            p, m = n, 1
        if m == 1:
            out.append((n, math.log(n), math.log(p) / math.sqrt(n)))
        n += 1
    return out


def background(t):
    return digamma(0.25 + 0.5j * np.asarray(t, dtype=float)).real - math.log(math.pi)


def pole_part(t, L):
    t = np.asarray(t, dtype=float)
    a = (np.exp(L * (0.5 + 1j * t)) - np.exp(-L * (0.5 + 1j * t))) / (0.5 + 1j * t)
    b = (np.exp(L * (-0.5 + 1j * t)) - np.exp(-L * (-0.5 + 1j * t))) / (-0.5 + 1j * t)
    return (a + b).real


def landscape(t, c, prime_limit=None, drop=()):
    """V_c(t). prime_limit: use prime powers below this instead of below c. drop: prime powers left out."""
    v = background(t) + pole_part(t, math.log(c))
    for k, s, w in prime_powers(prime_limit if prime_limit else c):
        if k in drop:
            continue
        v = v - 2 * w * np.cos(np.asarray(t) * s)
    return v


def far_field(u, dy, t_hi, step=0.002):
    """log10 brightness of the field u (on a grid of pitch dy) for heights 0 < t < t_hi."""
    nf = 1 << int(math.ceil(math.log2(2 * math.pi / (step * dy))))
    f = np.fft.fft(u, nf)
    t = 2 * np.pi * np.arange(nf // 2) / (nf * dy)
    keep = t < t_hi
    b = np.abs(f[: nf // 2][keep]) ** 2
    return t[keep], np.log10(b / b.max() + 1e-300)


def dips(t, logb, lo, hi, depth=1.0):
    """Local minima at least `depth` decades below both neighbouring maxima, compared with the zeros."""
    inside = (t > lo) & (t < hi)
    idx = np.where(inside[1:-1] & (logb[1:-1] < logb[:-2]) & (logb[1:-1] <= logb[2:]))[0] + 1
    mx = np.where((logb[1:-1] >= logb[:-2]) & (logb[1:-1] > logb[2:]))[0] + 1
    keep, deep = [], []
    for i in idx:
        j = np.searchsorted(mx, i)
        left = logb[mx[j - 1]] if j > 0 else logb[0]
        right = logb[mx[j]] if j < len(mx) else logb[-1]
        d = min(left, right) - logb[i]
        if d >= depth:
            keep.append(t[i])
            deep.append(d)
    keep, deep = np.array(keep), np.array(deep)
    zs = ZEROS[(ZEROS > lo) & (ZEROS < hi)]
    if len(zs) == 0:
        return {"zeros_in_range": 0, "found": 0, "false": int(len(keep)), "first_miss": None,
                "largest_error": None, "median_depth": None}
    if len(keep) == 0:
        return {"zeros_in_range": int(len(zs)), "found": 0, "false": 0, "first_miss": float(zs[0]) if len(zs) else None,
                "largest_error": None, "median_depth": None}
    near = np.abs(zs[:, None] - keep[None, :])
    hit = near.min(1) < TOL
    dip_is_true = near.min(0) < TOL
    miss = zs[~hit]
    return {"zeros_in_range": int(len(zs)), "found": int(hit.sum()), "false": int((~dip_is_true).sum()),
            "first_miss": float(miss[0]) if len(miss) else None,
            "largest_error": float(near.min(1)[hit].max()) if hit.any() else None,
            "median_depth": float(np.median(deep[dip_is_true])) if dip_is_true.any() else None}


def cavity(Tgrid, m, K, rng, window=None, trials=3):
    """Round trip = (slit)(mask)(slit). Tgrid: mask transmission on the FFT frequency grid.
    window: amplitude transmission of the slit on the m grid points (None = hard slit).
    Returns the list of output fields after K round trips from noise, and the top round-trip gains."""
    R = toeplitz(np.fft.ifft(Tgrid).real[:m])
    sw = None
    if window is not None:
        sw = np.sqrt(window)
        R = sw[:, None] * R * sw[None, :]
    w, U = eigh(R)
    w, U = w[::-1], U[:, ::-1]
    fields = []
    for _ in range(trials):
        a = rng.normal(size=m) + 1j * rng.normal(size=m)
        coef = (U.T @ a) * np.exp(K * np.log(np.clip(w / w[0], 1e-300, None)))
        g = U @ coef
        fields.append(g if sw is None else sw * g)
    return fields, w


def setup(c, nyq=None, slit_scale=1.0):
    """Grid for cut-off c: pitch dy, number of points m in the slit, FFT frequency grid."""
    L = math.log(c)
    nyq = nyq or max(490.0, 2 * math.pi * c)
    m = int(math.ceil(L * nyq / math.pi / 2) * 2)
    dy = L * slit_scale / m
    tg = 2 * np.pi * np.fft.fftfreq(NFFT, d=dy)
    return L, m, dy, tg


def summarise(rows):
    keys = ("found", "false")
    out = {k: [r[k] for r in rows] for k in keys}
    out["zeros_in_range"] = rows[0]["zeros_in_range"]
    out["first_miss"] = [r["first_miss"] for r in rows]
    out["largest_error"] = [r["largest_error"] for r in rows]
    out["median_depth"] = [r["median_depth"] for r in rows]
    return out


def show(tag, s):
    print("%-46s zeros %s of %d | false %s | first miss %s | depth %s" % (
        tag, s["found"], s["zeros_in_range"], s["false"],
        ["%.1f" % x if x is not None else "none" for x in s["first_miss"]],
        ["%.1f" % x if x is not None else "-" for x in s["median_depth"]]), flush=True)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(23)
    result = {}
    t0 = time.time()

    # ---------------- A. the ladder of the ideal system, c = 13
    c = 13
    L, m, dy, tg = setup(c)
    V = landscape(tg, c)
    vmin, vmax = float(V.min()), float(V.max())
    eps = 0.9 / (vmax - vmin)
    T0 = 1 - eps * (V - vmin)
    H = toeplitz(np.fft.ifft(V).real[:m])
    ev = eigh(H, eigvals_only=True)
    ladder = {("below_%g" % th): int((ev < th).sum()) for th in (1e-12, 1e-9, 1e-6, 1e-3, 1e-2, 0.1, 1.0)}
    result["A_ladder_c13"] = {"points_in_slit": m, "counts": ladder, "eps": eps, "V_min": vmin, "V_max": vmax,
                              "lowest_30": [float(x) for x in ev[:30]]}
    print("A. c = 13, %d points in the slit; number of states with energy below a threshold:" % m)
    print("     " + ", ".join("%s: %d" % (k.replace("below_", "< "), v) for k, v in ladder.items()))
    print("     energies 9 to 24:", " ".join("%.1e" % x for x in ev[8:24]))
    rowsA = []
    for K in (10, 30, 100, 1000, 10**4, 10**6):
        fields, _ = cavity(T0, m, K, rng, trials=4)
        rows = [dips(*far_field(u, dy, 105.0), 5, 101.5) for u in fields]
        s = summarise(rows)
        s["round_trips"] = K
        rowsA.append(s)
        show("A. %8d round trips, heights 5-101.5" % K, s)
    result["A_reach_c13"] = rowsA
    profile13, _ = cavity(T0, m, 10**4, np.random.default_rng(1), trials=1)
    prof13 = far_field(profile13[0], dy, 105.0)

    # ---------------- B. capacity against the cut-off
    cap = []
    profiles = {}
    for cc in (13, 30, 100, 300):
        Lc, mc, dyc, tgc = setup(cc)
        Vc = landscape(tgc, cc)
        e = 0.9 / (Vc.max() - Vc.min())
        Tc = 1 - e * (Vc - Vc.min())
        top = min(2 * math.pi * cc, 2400.0)
        row = {"cutoff": cc, "points_in_slit": mc, "top_height": top, "prime_powers": len(prime_powers(cc))}
        for label, eta in (("exact", 0.0), ("mask_1e-4", 1e-4), ("mask_1e-3", 1e-3)):
            Tn = Tc
            if eta:
                g = rng.normal(size=NFFT)
                g = 0.5 * (g + g[(-np.arange(NFFT)) % NFFT])
                Tn = Tc * (1 + eta * g)
            fields, gains = cavity(Tn, mc, 10**4, rng, trials=3)
            ff = [far_field(u, dyc, top + 5, step=0.004) for u in fields]
            rows = [dips(t, b, 5, top) for t, b in ff]
            row[label] = summarise(rows)
            show("B. c = %3d, %-9s heights 5-%.0f" % (cc, label, top), row[label])
            if label == "exact":
                profiles[cc] = ff[0]
                # how many states are within reach of double precision
                row["states_gain_within_1e-12"] = int((gains > gains[0] * (1 - 1e-12)).sum())
        cap.append(row)
        print("     (%.0f s so far)" % (time.time() - t0), flush=True)
    result["B_capacity"] = cap

    # ---------------- C. soft slit, c = 13
    soft = []
    Ls, ms, dys, tgs = setup(13)
    wide = 4 * ms                                      # grid four times wider than the slit
    y = (np.arange(wide) - (wide - 1) / 2) * dys
    for order in (1, 2, 4, 8, 16, 64, 256):
        win = np.exp(-math.log(2) * (2 * np.abs(y) / Ls) ** (2 * order))   # amplitude 1/2 at the slit edge
        edge = Ls / (4 * order)                                              # rough width of the edge
        fields, _ = cavity(T0, wide, 10**4, rng, window=win, trials=4)
        rows = [dips(*far_field(u, dys, 50.0), 5, 45) for u in fields]
        s = summarise(rows)
        s["order"] = order
        s["edge_width_over_slit"] = edge / Ls
        soft.append(s)
        show("C. soft slit, order %3d (edge %.3f of slit)" % (order, edge / Ls), s)
    hard_fields, _ = cavity(T0, ms, 10**4, rng, trials=4)
    s = summarise([dips(*far_field(u, dys, 50.0), 5, 45) for u in hard_fields])
    s["order"] = "hard"
    soft.append(s)
    show("C. hard slit", s)
    result["C_soft_slit"] = soft

    # ---------------- D. mask range and mask pixels, c = 13
    band = []
    for tmax in (20, 30, 50, 100, 200):
        for outside in ("opaque", "clear"):
            Tn = np.where(np.abs(tg) < tmax, T0, 0.0 if outside == "opaque" else 1.0)
            fields, _ = cavity(Tn, m, 10**4, rng, trials=4)
            s = summarise([dips(*far_field(u, dy, 50.0), 5, 45) for u in fields])
            s.update({"mask_range": tmax, "outside": outside})
            band.append(s)
            show("D. mask only up to height %3d, %s outside" % (tmax, outside), s)
    result["D_mask_range"] = band
    pix = []
    for dt in (0.02, 0.05, 0.1, 0.2, 0.5, 1.0):
        Vp = landscape(np.round(tg / dt) * dt, c)
        Tn = 1 - eps * (Vp - vmin)
        fields, _ = cavity(Tn, m, 10**4, rng, trials=4)
        s = summarise([dips(*far_field(u, dy, 50.0), 5, 45) for u in fields])
        s["pixel"] = dt
        pix.append(s)
        show("D. mask pixel %.2f in height" % dt, s)
    result["D_mask_pixels"] = pix

    # ---------------- E. slit width wrong for its mask, c = 13
    width = []
    for delta in (-5e-2, -1e-2, -1e-3, -1e-4, 1e-4, 1e-3, 1e-2, 5e-2):
        _, mw, dyw, tgw = setup(13, slit_scale=1 + delta)
        Vw = landscape(tgw, c)
        Tn = 1 - eps * (Vw - vmin)
        fields, _ = cavity(Tn, mw, 10**4, rng, trials=4)
        s = summarise([dips(*far_field(u, dyw, 50.0), 5, 45) for u in fields])
        s["relative_width_error"] = delta
        width.append(s)
        show("E. slit width wrong by %+.0e" % delta, s)
    result["E_slit_width"] = width

    # ---------------- F. missing and extra primes, c = 13
    pr = []
    cases = [("all prime powers below 13 (ideal)", None, ()), ("without 11", None, (11,)), ("without 9", None, (9,)),
             ("without 8", None, (8,)), ("without 4, 8, 9 (primes only)", None, (4, 8, 9)), ("without 2", None, (2,)),
             ("extra: prime powers below 17", 17, ()), ("extra: prime powers below 50", 50, ()),
             ("extra: prime powers below 1000", 1000, ())]
    for name, lim, drop in cases:
        Vp = landscape(tg, c, prime_limit=lim, drop=drop)
        Hp = toeplitz(np.fft.ifft(Vp).real[:m])
        low = float(eigh(Hp, eigvals_only=True, subset_by_index=[0, 0])[0])
        e = 0.9 / (Vp.max() - Vp.min())
        Tn = 1 - e * (Vp - Vp.min())
        fields, _ = cavity(Tn, m, 10**4, rng, trials=4)
        s = summarise([dips(*far_field(u, dy, 50.0), 5, 45) for u in fields])
        s.update({"case": name, "lowest_energy": low})
        pr.append(s)
        show("F. %-34s E0 %+.1e" % (name, low), s)
    result["F_primes"] = pr

    # ---------------- G. absorbing mask, T = exp(-a e (V - Vmin))
    absorb = []
    for scale in (1.0, 0.3, 0.1, 0.01, 0.001):
        Tn = np.exp(-scale * eps * (V - vmin))
        for K in (10**4, 10**6):
            fields, _ = cavity(Tn, m, K, rng, trials=4)
            s = summarise([dips(*far_field(u, dy, 50.0), 5, 45) for u in fields])
            s.update({"strength": scale, "min_transmission": float(Tn.min()), "round_trips": K})
            absorb.append(s)
            show("G. absorbing mask, min T %.3f, %.0e trips" % (Tn.min(), K), s)
    result["G_absorbing_mask"] = absorb

    (OUT / "summary.json").write_text(json.dumps(result, indent=1))

    # ---------------- figure
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    cs = [r["cutoff"] for r in cap]
    ax[0].plot(cs, [r["exact"]["zeros_in_range"] for r in cap], color=TEXT_2, lw=1.2, ls="--", marker="o", ms=4,
               label="zeta zeros below height 2 pi c")
    ax[0].plot(cs, [np.mean(r["exact"]["found"]) for r in cap], color=BLUE, lw=2, marker="o", ms=6, label="shown by the ideal cavity")
    ax[0].plot(cs, [np.mean(r["mask_1e-4"]["found"]) for r in cap], color=AQUA, lw=2, marker="o", ms=6, label="mask wrong by 1 in 10,000")
    ax[0].plot(cs, [np.mean(r["mask_1e-3"]["found"]) for r in cap], color=ORANGE, lw=2, marker="o", ms=6, label="mask wrong by 1 in 1,000")
    ax[0].set_xscale("log")
    ax[0].set_yscale("log")
    ax[0].set_xticks(cs, [str(x) for x in cs])
    ax[0].minorticks_off()
    ax[0].set_xlabel("cut-off c (slit width = ln c)")
    ax[0].set_ylabel("number of zeros")
    ax[0].set_title("A wider slit shows more zeros", loc="left", fontsize=12)
    ax[0].legend(frameon=False, fontsize=9)
    ax[0].grid(True, color=GRID, lw=0.6)

    t100, b100 = profiles[100]
    sel = t100 < 80
    ax[1].plot(t100[sel], b100[sel], color=BLUE, lw=1.2)
    for z in ZEROS[ZEROS < 80]:
        ax[1].axvline(z, color=TEXT_2, lw=0.4, ls=":")
    ax[1].set_xlim(0, 80)
    ax[1].set_xlabel("height t (dotted: zeta zeros)")
    ax[1].set_ylabel("brightness (powers of ten)")
    ax[1].set_title("Cavity output at cut-off 100, after 10,000 round trips", loc="left", fontsize=12)
    ax[1].grid(True, color=GRID, lw=0.6)

    orders = [s["order"] for s in soft if s["order"] != "hard"]
    ax[2].plot(orders, [np.mean(s["found"]) for s in soft if s["order"] != "hard"], color=BLUE, lw=2, marker="o", ms=6,
               label="true zeros shown (of %d)" % soft[0]["zeros_in_range"])
    ax[2].plot(orders, [np.mean(s["false"]) for s in soft if s["order"] != "hard"], color=ORANGE, lw=2, marker="o", ms=6,
               label="false dips")
    ax[2].set_xscale("log", base=2)
    ax[2].set_xlabel("sharpness of the slit edge (1 = Gaussian beam, large = hard edge)")
    ax[2].set_ylabel("number of dips, heights 5 to 45")
    ax[2].set_title("The slit needs a hard edge", loc="left", fontsize=12)
    ax[2].legend(frameon=False, fontsize=9)
    ax[2].grid(True, color=GRID, lw=0.6)
    fig.tight_layout()
    fig.savefig(OUT / "fig1_device_limits.png", dpi=150)
    print("done in %.0f s" % (time.time() - t0))


if __name__ == "__main__":
    main()
