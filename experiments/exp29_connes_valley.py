"""Experiment 29: the valley of the Connes object.

The project has two pictures of the zeta zeros:

  1. the "valley" (Wu-Sprung potential): a curve V(x) such that a quantum particle in it has a given
     list of numbers as its energy levels (experiments 1, 7, 10, 12);
  2. the Connes-Consani-Moscovici operator at a cut-off c (experiments 3, 18, 19, 24): its N positive
     eigenvalues are the zeta zeros (to many digits) up to the height 4 pi c, and something else above.

This script joins the two: it builds the valley whose levels are the eigenvalues of the Connes operator
and compares it with the valley of the true zeros and with the valley of equally spaced levels
(spacing 2 pi / L, L = ln c: the plain "ring").

A valley built from a list of levels has these levels by construction. So nothing here can be a test
of the levels; the content is only in how the shapes compare.

Run from the project folder (double precision, small arrays, 2 threads):

    PYTHONPATH=src ./.venv/bin/python experiments/exp29_connes_valley.py [part ...]

The stored results were made by running the parts one after another, each as its own command (one
process at a time). The memory of each part is written at the end of its block in results/exp29/run.log;
the largest part is "compare" (the independent matrix solver), which stays below 1 GB.

Parts (default: all, in this order):

    ncheck    zeros of the stored ground states of experiment 19 at the doubled matrix size N = 480
              (c = 5, 8, 13, 20), to see what depends on the matrix size.  About 4 minutes, cached.
    levels    the levels alone: where the join is, how sharp, what the levels do above it
    smooth    Q2: the smooth Connes valley in closed form (Abel inversion)
    build     Q1: build the valleys with the project's dressing method (zv.dress_ode), check their levels
    compare   Q1/Q2: compare the shapes
    wiggle    Q3: the fine structure
    noise     Q4: where the valley of a damaged system sits between the zeta valley and the ring parabola
              (c = 13, matrix size 80: exact system, system without primes, prime weights with random
              errors of 11 sizes x 8 draws, and the 40 stored random-prime draws of experiment 21)
    figures   the three figures
    summary   write results/exp29/summary.json from the parts

Outputs: results/exp29/ (summary.json, run.log, fig1_connes_valley.png, fig2_join.png,
fig3_fine_structure.png, and the caches parts/*.json, valleys/*.npz, levels_N480.json).
"""

from __future__ import annotations

import os

for _v in ("NUMBA_NUM_THREADS", "OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "2")  # machine safety: this experiment may use 2 threads

import json
import math
import sys
import time

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d

from zv import RESULTS, smooth
from zv.dress_ode import dressing_valley_ode
from zv.shoot import levels_by_shooting
from zv.solver import Solver
from zv.zeros import load_zeros_float

OUT = RESULTS / "exp29"
PARTS = OUT / "parts"
VALLEYS = OUT / "valleys"
CUTOFFS = (5, 8, 13, 20, 30, 40, 50)  # the seven stored cut-offs of experiment 24
MAIN = (13, 30, 50)  # the three cut-offs of question 1
H_GRID = 2.5e-4  # grid step of the dressing method
SAVE_EVERY = 4  # valleys are stored on a grid of step 1e-3
TWO_PI = 2.0 * math.pi

_LOG = None


def log(*args):
    text = " ".join(str(a) for a in args)
    print(text, flush=True)
    if _LOG is not None:
        _LOG.write(text + "\n")
        _LOG.flush()


def save_part(name: str, data: dict):
    PARTS.mkdir(parents=True, exist_ok=True)
    (PARTS / f"{name}.json").write_text(json.dumps(data, indent=1))


def load_part(name: str) -> dict:
    return json.loads((PARTS / f"{name}.json").read_text())


# ----------------------------------------------------------------------------------------------
# level lists
# ----------------------------------------------------------------------------------------------
def stored_run(c: int) -> dict:
    """The stored run of experiment 24 at cut-off c."""
    path = next((RESULTS / "exp24" / "runs").glob(f"c{c}_N*.json"))
    d = json.loads(path.read_text())
    L = float(d["L"])
    ev = np.array([float(s) for s in d["all_zeros_of_transform"]])
    return {
        "c": c,
        "N": int(d["N"]),
        "L": L,
        "spacing": TWO_PI / L,
        "join": 4.0 * math.pi * c,
        "levels": ev,
        "signed_errors": np.array([float(s) for s in d["signed_errors"]]),
        "file": str(path.relative_to(RESULTS.parent)),
    }


def kept_levels(ev: np.ndarray, N: int, spacing: float) -> np.ndarray:
    """Eigenvalues not above the highest ring mode of the matrix, 2 pi N / L.

    The few eigenvalues above it are made by the finite matrix size (part `ncheck` shows that they
    are gone when the matrix is doubled), so they are not part of the object.
    """
    return ev[ev <= N * spacing]


def levels_N480() -> dict:
    return {int(k): np.array(v) for k, v in json.loads((OUT / "levels_N480.json").read_text())["levels"].items()}


def zeta_count(E):
    return smooth.smooth_count(E)


def zeta_density(E):
    return np.log(np.asarray(E, dtype=float) / TWO_PI) / TWO_PI


def missing_levels_at_join(c: float) -> float:
    """m_J: how many ring levels below 4 pi c have no partner among the zeros (smooth counts).

    Ring level k sits at 2 pi k / L, so its smooth count is E L / 2 pi - 1/2. At E = 4 pi c this is
    2 c ln c - 1/2. The zeta count there is 2 c ln(2c/e) + 7/8. Difference: 2 c (1 - ln 2) - 11/8.
    """
    return 2.0 * c * (1.0 - math.log(2.0)) - 11.0 / 8.0


# ----------------------------------------------------------------------------------------------
# part ncheck: the same object at the doubled matrix size
# ----------------------------------------------------------------------------------------------
def part_ncheck():
    """Zeros of the transform of the ground states that experiment 19 stored for N = 480.

    Experiment 19 kept the ground-state vector (60 digits) for two matrix sizes. For c = 5, 8, 13, 20
    60 digits are enough to find all zeros again (for c = 30 and more they are not: the entries of
    the vector span more than 60 orders of magnitude). The zeros are found with the project's own
    certified routine zv.ccm.ccm_zeros.
    """
    path = OUT / "levels_N480.json"
    if path.exists():
        log("ncheck: kept", path.name)
        return
    from flint import arb

    from zv import ccm

    out = {"note": "positive zeros of the transform of the ground state stored by experiment 19, N = 480", "levels": {}, "max_radius": {}, "seconds": {}, "check_N240_against_exp24": {}}
    for c in (5, 8, 13, 20):
        for N in (240, 480):
            t0 = time.time()
            d = json.loads((RESULTS / "exp19" / "runs" / f"c{c}_N{N}.json").read_text())
            with ccm.working_precision(512):
                xi = [arb(s) for s in d["xi"]]
                total = xi[0] + 2 * sum(xi[1:], arb(0))
                xi = [v / total for v in xi]  # the routine wants the entries to add up to 1
                zeros, _ = ccm.ccm_zeros(xi, arb(d["L"]), start_prec=256)
                z = np.array([float(t.mid()) for t in zeros])
                rad = max(float(t.rad()) for t in zeros)
            if N == 240:
                diff = float(np.max(np.abs(z - stored_run(c)["levels"])))
                out["check_N240_against_exp24"][c] = diff
                log(f"ncheck c={c:2d} N=240: largest difference to the stored list of experiment 24: {diff:.2e}  ({time.time() - t0:.0f} s)")
            else:
                out["levels"][c] = [float(v) for v in z]
                out["max_radius"][c] = rad
                out["seconds"][c] = time.time() - t0
                log(f"ncheck c={c:2d} N=480: {len(z)} zeros, largest certified radius {rad:.1e}  ({time.time() - t0:.0f} s)")
    path.write_text(json.dumps(out))


# ----------------------------------------------------------------------------------------------
# part levels: what the levels alone say
# ----------------------------------------------------------------------------------------------
ERROR_THRESHOLDS = (1e-9, 1e-6, 1e-3, 1e-2, 0.1, 0.5)  # in units of the local mean gap of the zeros
PRIME_POWERS = (2, 3, 4, 5, 7, 8, 9, 11, 13, 16, 17, 19, 23, 25, 27, 29, 31, 32, 37, 41, 43, 47, 49)


def trend_above_join(E, m):
    """Least-squares fit m(E) = a + b / E + d / E^2 (the slow part of the offset above the join)."""
    X = np.vstack([np.ones_like(E), 1.0 / E, 1.0 / E**2]).T
    coef = np.linalg.lstsq(X, m, rcond=None)[0]
    return coef, X @ coef


def line_spectrum(E, shift, tau):
    """|sum_n shift_n w_n exp(i tau E_n)|^2 with a Hann window w, divided by its median."""
    w = np.hanning(len(E))
    P = np.abs(((shift * w)[None, :] * np.exp(1j * tau[:, None] * E[None, :])).sum(axis=1)) ** 2
    return P / np.median(P)


def wave_fit_share(E, shift, taus) -> float:
    """Share of the variance of `shift` that a least-squares sum of cos(tau E), sin(tau E) over the given tau explains."""
    X = np.hstack([np.cos(np.outer(E, taus)), np.sin(np.outer(E, taus)), np.ones((len(E), 1))])
    coef = np.linalg.lstsq(X, shift, rcond=None)[0]
    return float(1.0 - np.var(shift - X @ coef) / np.var(shift))


def part_levels():
    zeros = load_zeros_float(100000)
    try:
        big = levels_N480()
    except FileNotFoundError:
        big = {}
    out = {"cutoffs": {}, "thresholds_in_gaps": list(ERROR_THRESHOLDS)}
    log("\n=== part levels ===")
    log(" c    N  kept  below 4pi c  4pi c    m_J(formula)  m just above join  outliers  top ring mode/4pi c  largest eigenvalue")
    for c in CUTOFFS:
        r = stored_run(c)
        ev, N, sp, EJ = r["levels"], r["N"], r["spacing"], r["join"]
        keep = kept_levels(ev, N, sp)
        n_all = np.arange(1, N + 1)
        nJ = int(np.searchsorted(ev, EJ))
        m = ev / sp - n_all  # offset from the ring: level n sits at ring position n + m
        e = {
            "N": N,
            "L": r["L"],
            "ring_spacing": sp,
            "join_4pi_c": EJ,
            "top_ring_mode": N * sp,
            "top_ring_mode_over_join": N * sp / EJ,
            "levels_kept": int(len(keep)),
            "outliers_above_top_ring_mode": int(N - len(keep)),
            "largest_eigenvalue": float(ev[-1]),
            "levels_below_join": nJ,
            "zeta_zeros_below_join": int(np.searchsorted(zeros, EJ)),
            "ring_levels_below_join": EJ / sp,
            "m_J_formula": missing_levels_at_join(c),
            "m_first_5_levels_above_join": [float(v) for v in m[nJ : nJ + 5]],
        }
        # --- the join seen from the zeta side: where the error passes a given part of a gap
        nz = len(r["signed_errors"])
        err = np.abs(r["signed_errors"])
        gap = TWO_PI / np.log(zeros[:nz] / TWO_PI)
        e["error_passes"] = {}
        for thr in ERROR_THRESHOLDS:
            bad = np.nonzero(err > thr * gap)[0]
            if len(bad):
                i = int(bad[0])
                e["error_passes"][f"{thr:g}"] = {"zero_number": i + 1, "height": float(zeros[i]), "height_over_join": float(zeros[i] / EJ)}
        # --- the join seen from the ring side: density and regularity of the levels in windows
        k = keep
        rows = []
        win = max(8, int(round(0.12 * nJ)))
        for i0 in range(0, len(k) - win, max(1, win // 4)):
            seg = k[i0 : i0 + win + 1]
            mid = 0.5 * (seg[0] + seg[-1])
            dens = win / (seg[-1] - seg[0])
            g = np.diff(seg)
            ratio = np.minimum(g[1:], g[:-1]) / np.maximum(g[1:], g[:-1])
            rows.append([mid / EJ, dens / (r["L"] / TWO_PI), float(zeta_density(mid) / (r["L"] / TWO_PI)), float(np.std(g) / np.mean(g)), float(ratio.mean())])
        e["windows"] = {"levels_per_window": win, "columns": ["E/4pi c", "density/ring density", "zeta density/ring density", "std of gaps/mean gap", "mean gap ratio r"], "rows": rows}
        # --- above the join: slow offset m(E) and the fast part
        sel = (k > 1.15 * EJ) & (k < 0.85 * N * sp)
        if sel.sum() >= 12:
            Ek = k[sel]
            mk = Ek / sp - (np.nonzero(sel)[0] + 1)
            coef, fit = trend_above_join(Ek, mk)
            e["above_join_N_stored"] = {
                "range_over_join": [float(Ek[0] / EJ), float(Ek[-1] / EJ)],
                "levels": int(sel.sum()),
                "m_times_E_over_mJ_EJ_median": float(np.median(mk * Ek) / (missing_levels_at_join(c) * EJ)),
                "rms_fast_shift_in_ring_spacings": float(np.std(mk - fit)),
                "rms_gap_minus_1": float(np.std(np.diff(Ek) / sp)),
            }
        out["cutoffs"][c] = e
        log(f"{c:2d}  {N:4d}  {len(keep):4d}  {nJ:5d}       {EJ:7.2f}  {e['m_J_formula']:8.2f}      {np.mean(m[nJ:nJ+5]):8.2f}          {N - len(keep):3d}        {N * sp / EJ:6.2f}            {ev[-1]:9.1f}")

    log("\nheight where the error of a zero first passes a given part of the local gap, divided by 4 pi c:")
    log(" c    " + "  ".join(f"{t:>7g}" for t in ERROR_THRESHOLDS))
    for c in CUTOFFS:
        e = out["cutoffs"][c]["error_passes"]
        log(f"{c:2d}    " + "  ".join(f"{e[f'{t:g}']['height_over_join']:7.3f}" if f"{t:g}" in e else "      -" for t in ERROR_THRESHOLDS))
    # how the width of the zone below the join scales with c:  1 - E_thr / 4 pi c  ~  c^(-p)
    out["zone_scaling"] = {}
    for thr in (1e-6, 1e-3, 1e-2):
        cs = np.array([c for c in CUTOFFS if c >= 13], dtype=float)
        w = np.array([1.0 - out["cutoffs"][int(c)]["error_passes"][f"{thr:g}"]["height_over_join"] for c in cs])
        p = np.polyfit(np.log(cs), np.log(w), 1)
        # the curve of experiment 24: error ~ exp(c h(x)), h(x) = -4 pi + 2 pi^2 x - 2 g(x) ~ -(8 sqrt(2) pi / 3) (1 - x)^(3/2)
        out["zone_scaling"][f"{thr:g}"] = {"cutoffs": [int(v) for v in cs], "width_1_minus_x": [float(v) for v in w], "fitted_exponent": float(p[0]), "exponent_from_exp24_curve": -2.0 / 3.0}
        log(f"zone below the join, error > {thr:g} gap: 1 - E/4pi c = " + ", ".join(f"{v:.3f}" for v in w) + f"  for c = 13..50; fitted power of c: {p[0]:+.2f} (the curve of experiment 24 gives -0.67)")

    # --- the offset above the join on one scale: m / m_J at fixed E / 4 pi c, all cut-offs, both matrix sizes
    fracs = (1.03, 1.06, 1.1, 1.14, 1.2, 1.3, 1.5, 2.0, 3.0)
    out["offset_over_mJ_at_E_over_join"] = {"E_over_join": list(fracs), "one_over_E_over_join": [1.0 / f for f in fracs], "stored": {}, "N480": {}}

    def offset_row(E, c):
        """Mean of m / m_J in a window around f x 4 pi c (half-width: 0.02 x 4 pi c, at least 3 ring spacings; the window must lie above the join)."""
        sp, EJ, mJ = TWO_PI / math.log(c), 4.0 * math.pi * c, missing_levels_at_join(c)
        m = E / sp - np.arange(1, len(E) + 1)
        half = max(0.02 * EJ, 3.0 * sp)
        row = []
        for f in fracs:
            w = np.abs(E - f * EJ) < half
            ok = (f * EJ - half >= EJ) and (f * EJ + half <= E[-1]) and w.sum() >= 3
            row.append(float(m[w].mean() / mJ) if ok else None)
        return row

    log("\noffset above the join, m / m_J, at fixed E / 4 pi c (stored lists; second line: matrix size 480):")
    log(" E/4pi c      " + "  ".join(f"{f:6.2f}" for f in fracs))
    log(" 1/(E/4pi c)  " + "  ".join(f"{1.0 / f:6.3f}" for f in fracs))
    for c in CUTOFFS:
        r = stored_run(c)
        row = offset_row(kept_levels(r["levels"], r["N"], r["spacing"]), c)
        out["offset_over_mJ_at_E_over_join"]["stored"][c] = row
        log(f" c={c:2d} N={r['N']:3d}  " + "  ".join(f"{v:6.3f}" if v is not None else "     -" for v in row))
        if c in big:
            row = offset_row(kept_levels(big[c], 480, r["spacing"]), c)
            out["offset_over_mJ_at_E_over_join"]["N480"][c] = row
            log(f" c={c:2d} N=480  " + "  ".join(f"{v:6.3f}" if v is not None else "     -" for v in row))

    # --- the doubled matrix: what depends on N
    out["N480"] = {}
    log("\nmatrix size 240 against 480 (difference of the same level, in ring spacings):")
    for c, zb in big.items():
        r = stored_run(c)
        ev, sp, EJ = r["levels"], r["spacing"], r["join"]
        keep = kept_levels(ev, r["N"], sp)
        d = np.abs(keep - zb[: len(keep)]) / sp
        bands = {}
        for lo, hi in ((0.0, 0.9), (0.9, 1.1), (1.1, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 5.0), (5.0, 9.0), (9.0, 16.0)):
            b = (keep / EJ >= lo) & (keep / EJ < hi)
            if b.sum():
                bands[f"{lo:g}-{hi:g}"] = {"levels": int(b.sum()), "max": float(d[b].max()), "median": float(np.median(d[b]))}
        n = np.arange(1, len(zb) + 1)
        k2 = kept_levels(zb, 480, sp)
        sel = (k2 > 1.15 * EJ) & (k2 < 0.85 * 480 * sp)
        Ek = k2[sel]
        mk = Ek / sp - n[: len(k2)][sel]
        coef, fit = trend_above_join(Ek, mk)
        fast = mk - fit
        e = {
            "outliers_N480": int(480 - len(k2)),
            "difference_240_480_by_band_of_E_over_join": bands,
            "trend_m_a_b_d": [float(v) for v in coef],
            "range_over_join": [float(Ek[0] / EJ), float(Ek[-1] / EJ)],
            "levels_used": int(sel.sum()),
            "m_at_multiples_of_join": {},
            "fast_shift_rms_by_band": {},
        }
        for mult in (1.2, 1.5, 2, 3, 4, 6, 8, 12, 16, 24):
            if Ek[0] <= mult * EJ <= Ek[-1]:
                near = np.abs(Ek - mult * EJ) < 6 * sp
                e["m_at_multiples_of_join"][f"{mult:g}"] = {"m": float(mk[near].mean()), "m_E_over_mJ_EJ": float((mk[near] * Ek[near]).mean() / (missing_levels_at_join(c) * EJ))}
        for lo, hi in ((1.15, 1.5), (1.5, 2.0), (2.0, 3.0), (3.0, 4.5), (4.5, 6.5), (6.5, 10.0), (10.0, 15.0), (15.0, 26.0)):
            b = (Ek / EJ >= lo) & (Ek / EJ < hi)
            if b.sum() > 5:
                e["fast_shift_rms_by_band"][f"{lo:g}-{hi:g}"] = {"levels": int(b.sum()), "rms_shift": float(fast[b].std()), "rms_gap_minus_1": float(np.std(np.diff(Ek[b]) / sp))}
        # line spectrum of the fast part: are the primes there?
        tau = np.arange(0.02, r["L"] + 0.2, 0.001)
        P = line_spectrum(Ek, fast, tau)
        lines = {}
        for q in range(2, c + 1):
            t0 = math.log(q)
            near = np.abs(tau - t0) <= 0.012
            mirror = np.abs(tau - (r["L"] - t0)) <= 0.012
            lines[q] = {"ln": t0, "power_over_median": float(P[near].max()) if near.any() else None, "mirror_at_L_minus_ln": float(P[mirror].max()) if mirror.any() else None, "is_prime_power": q in PRIME_POWERS}
        pk = [i for i in range(1, len(tau) - 1) if P[i] > P[i - 1] and P[i] > P[i + 1]]
        pk = sorted(pk, key=lambda i: -P[i])[:12]
        e["line_spectrum"] = {
            "what": "power spectrum of the fast part of the level shifts above the join against tau; median = 1; the levels are almost equally spaced, so a line at tau also shows at L - tau",
            "at_integers": lines,
            "strongest_peaks": [[float(tau[i]), float(P[i])] for i in pk],
            "share_of_power_within_0.012_of_prime_power_lines_or_mirrors": None,
        }
        mask = np.zeros(len(tau), dtype=bool)
        for q in range(2, c):  # q = c is left out: tau = L is the ring's own period, the slow trend leaks in there
            if q in PRIME_POWERS:
                mask |= (np.abs(tau - math.log(q)) <= 0.012) | (np.abs(tau - (r["L"] - math.log(q))) <= 0.012)
        inside = tau <= r["L"]
        e["line_spectrum"]["share_of_power_within_0.012_of_prime_power_lines_or_mirrors"] = float(P[mask & inside].sum() / P[inside].sum())
        e["line_spectrum"]["share_of_tau_range_covered_by_these_windows"] = float((mask & inside).sum() / inside.sum())
        # how much of the fast part is a sum of waves cos / sin (E ln q), q the prime powers below c?
        # control: the same number of frequencies drawn at random between 0.1 and L - 0.1 (300 draws)
        qs = [q for q in range(2, c) if q in PRIME_POWERS]
        share_primes = wave_fit_share(Ek, fast, [math.log(q) for q in qs])
        rng = np.random.default_rng(29)
        rand = np.array([wave_fit_share(Ek, fast, list(rng.uniform(0.1, r["L"] - 0.1, len(qs)))) for _ in range(300)])
        e["waves_at_prime_powers"] = {"prime_powers": qs, "share_of_variance": share_primes, "random_frequencies_mean": float(rand.mean()), "random_frequencies_max_of_300": float(rand.max())}
        np.savez_compressed(PARTS / f"line_spectrum_c{c}.npz", tau=tau, P=P, E=Ek, fast=fast, m=mk, fit=fit)
        # the eigenvalues that were dropped from the stored list, and what the doubled matrix has at the same level numbers
        dropped = ev[len(keep) :]
        e["dropped_eigenvalues_of_stored_list"] = [float(v) for v in dropped]
        e["same_level_numbers_at_N480"] = [float(v) for v in zb[len(keep) : len(keep) + len(dropped)]]
        e["dropped_eigenvalues_at_N480"] = [float(v) for v in zb[len(k2) :]]
        out["N480"][c] = e
        log(f" c={c:2d}: " + "; ".join(f"E/4pi c {k}: median {v['median']:.4f} max {v['max']:.3f}" for k, v in bands.items()))
        log(
            f"       dropped from the stored list (levels {len(keep) + 1} to {len(ev)}): " + ", ".join(f"{v:.1f}" for v in dropped)
            + f";  the same level numbers at matrix size 480: " + ", ".join(f"{v:.1f}" for v in e["same_level_numbers_at_N480"])
            + f";  dropped at matrix size 480 (above its highest ring mode {480 * sp:.1f}): " + ", ".join(f"{v:.1f}" for v in e["dropped_eigenvalues_at_N480"])
        )
        log(f"       offset m above the join: " + ", ".join(f"{k}x: {v['m']:.2f}" for k, v in e["m_at_multiples_of_join"].items()) + f"   (m_J = {missing_levels_at_join(c):.2f})")
        log(f"       fast part of the shifts (ring spacings): " + ", ".join(f"{k}: {v['rms_shift']:.3f}" for k, v in e["fast_shift_rms_by_band"].items()))
        log(f"       lines (power/median) at ln q: " + ", ".join(f"{q}{'*' if v['is_prime_power'] else ''}: {v['power_over_median']:.0f}" for q, v in lines.items() if v["power_over_median"] is not None))
        wv = e["waves_at_prime_powers"]
        log(f"       waves at ln q, q = {qs}: {wv['share_of_variance']:.3f} of the variance of the fast part; the same number of random frequencies: {wv['random_frequencies_mean']:.3f} on average, {wv['random_frequencies_max_of_300']:.3f} at most (300 draws)")
        log(f"       share of the power within 0.012 of a prime-power line or its mirror: {e['line_spectrum']['share_of_power_within_0.012_of_prime_power_lines_or_mirrors']:.2f} (these windows cover {e['line_spectrum']['share_of_tau_range_covered_by_these_windows']:.2f} of the range)")
    save_part("levels", out)



# ----------------------------------------------------------------------------------------------
# part smooth (Q2): the smooth Connes valley in closed form
# ----------------------------------------------------------------------------------------------
# Convention of the project (zv.smooth): -psi'' + V psi = E psi, the levels are the heights themselves.
# For a symmetric valley the semiclassical count of levels below E is (2/pi) int_0^x(E) sqrt(E - V) dx.
# Solving for the valley (Abel inversion) gives its half-width at energy V:
#
#     x(V) = int_{V0}^{V}  N'(E) / sqrt(V - E)  dE ,        N(V0) = 0.
#
# Also N'(E) = T(E) / 2 pi, where T(E) is the time of one full swing of a classical particle with
# energy E in the valley (with the "mass" of this convention, speed = 2 sqrt(E - V)).
#
#   zeta:   N'(E) = ln(E / 2 pi) / 2 pi          -> zv.smooth.x_of_V (Wu and Sprung)
#   ring:   N(E)  = E L / 2 pi - 1/2             -> x(V) = (L/pi) sqrt(V - pi/L), that is the parabola
#                                                    V(x) = pi/L + (pi x / L)^2   (exact, not only smooth:
#                                                    a harmonic oscillator has equally spaced levels)
#   Connes: zeta count up to E_J = 4 pi c, then slope L / 2 pi ("ideal" model). With a = sqrt(V - E_J),
#           s = sqrt(V):
#               x_C(V) = x_zeta(V) - (1/pi) [ a ln(E_J / (2 pi e^2 c)) + s ln((s + a)/(s - a)) ]
#           "refined" model: the count above the join is E L / 2 pi - 1/2 - m_J E_J / E (the offset
#           from the ring decays like 1/E, as measured in part `levels`); this adds
#               + m_J E_J [ a / (V E_J) + ln((s + a)/(s - a)) / (2 V^(3/2)) ].


def ring_halfwidth(V, L):
    return (L / math.pi) * np.sqrt(np.maximum(np.asarray(V, dtype=float) - math.pi / L, 0.0))


def ring_parabola(x, L):
    return math.pi / L + (math.pi * np.asarray(x, dtype=float) / L) ** 2


def connes_halfwidth(V, c: float, refined: bool = False):
    """Half-width of the smooth Connes valley at energy V (closed form, see the comment above)."""
    V = np.atleast_1d(np.asarray(V, dtype=float))
    EJ = 4.0 * math.pi * c
    out = np.array(smooth.x_of_V(V), dtype=float)
    up = V > EJ
    s = np.sqrt(V[up])
    a = np.sqrt(V[up] - EJ)
    lg = np.log((s + a) / (s - a))
    out[up] -= (a * math.log(EJ / (TWO_PI * math.e**2 * c)) + s * lg) / math.pi
    if refined:
        A = missing_levels_at_join(c) * EJ
        out[up] += A * (a / (V[up] * EJ) + lg / (2.0 * V[up] ** 1.5))
    return out


def connes_halfwidth_by_quadrature(V: float, c: float, refined: bool = False) -> float:
    """The same by one numerical integral (substitution E = V - a^2 removes the end-point singularity)."""
    EJ, L, V0 = 4.0 * math.pi * c, math.log(c), smooth.V0_LITERATURE
    A = missing_levels_at_join(c) * EJ if refined else 0.0

    def dens(E):
        return math.log(E / TWO_PI) / TWO_PI if E <= EJ else L / TWO_PI + A / E**2

    f = lambda a: 2.0 * dens(V - a * a)  # noqa: E731
    a_top = math.sqrt(V - V0)
    if V <= EJ:
        return quad(f, 0.0, a_top, limit=200, epsabs=1e-12, epsrel=1e-12)[0]
    aj = math.sqrt(V - EJ)
    return quad(f, 0.0, aj, limit=200, epsabs=1e-12, epsrel=1e-12)[0] + quad(f, aj, a_top, limit=200, epsabs=1e-12, epsrel=1e-12)[0]


def part_smooth():
    from scipy.optimize import brentq

    log("\n=== part smooth (Q2) ===")
    out = {"formula_check": {}, "cutoffs": {}}
    worst = 0.0
    for c in (13, 50):
        for refined in (False, True):
            for mult in (0.5, 1.0001, 1.01, 1.2, 2.0, 5.0):
                V = mult * 4 * math.pi * c
                d = abs(float(connes_halfwidth(V, c, refined)[0]) - connes_halfwidth_by_quadrature(V, c, refined))
                worst = max(worst, d)
    out["formula_check"]["largest_difference_closed_form_minus_quadrature"] = worst
    log(f"closed form against one numerical integral (24 cases): largest difference {worst:.1e}")
    log("  c     L    x at 4pi c  asymptotic  ring parabola  ratio   x at 2pi c  asymptotic   equal widths at E/4pi c  equal counts at E/4pi c")
    for c in CUTOFFS + (100, 250, 1000):
        L, EJ = math.log(c), 4.0 * math.pi * c
        xJ = float(smooth.x_of_V(EJ))
        x2 = float(smooth.x_of_V(EJ / 2))
        e = {
            "L": L,
            "half_width_at_4pi_c": xJ,
            "asymptotic_2_sqrt(c/pi)_(L+ln8-2)": 2.0 * math.sqrt(c / math.pi) * (L + math.log(8.0) - 2.0),
            "ring_parabola_half_width_at_4pi_c": float(ring_halfwidth(EJ, L)),
            "half_width_at_2pi_c": x2,
            "asymptotic_sqrt(2c/pi)_(L+ln4-2)": math.sqrt(2.0 * c / math.pi) * (L + math.log(4.0) - 2.0),
            "ring_parabola_half_width_at_2pi_c": float(ring_halfwidth(EJ / 2, L)),
            "swing_time_at_2pi_c": math.log(c),
            "swing_time_at_4pi_c": math.log(2 * c),
            "zeta_density_over_ring_density_at_join": math.log(2 * c) / L,
        }
        e["ratio_to_ring_at_4pi_c"] = xJ / e["ring_parabola_half_width_at_4pi_c"]
        # energy where the zeta valley and the ring parabola are equally wide (smooth formulas: e^2/8 of 4 pi c)
        e["equal_width_energy_over_join"] = brentq(lambda E: float(smooth.x_of_V(E)) - float(ring_halfwidth(E, L)), 0.3 * EJ, 3.0 * EJ) / EJ
        # energy where the two smooth counts are equal (large c: e/2 of 4 pi c)
        e["equal_count_energy_over_join"] = brentq(lambda E: float(zeta_count(E)) - (E * L / TWO_PI - 0.5), 0.6 * EJ, 5.0 * EJ) / EJ
        # the overhang of the smooth models just above the join: the half-width first DEcreases
        for name, refined in (("ideal", False), ("refined", True)):
            V = EJ + np.linspace(0.0, 0.2 * EJ, 200001)[1:]
            x = connes_halfwidth(V, c, refined)
            i = int(np.argmin(x))
            e[f"overhang_{name}"] = {"energy_range_above_join": float(V[i] - EJ), "in_ring_spacings": float((V[i] - EJ) * L / TWO_PI), "depth_in_x": float(xJ - x[i])}
        # far above the join: distance to the ring parabola
        e["ring_minus_connes_half_width"] = {}
        for mult in (1.1, 1.5, 2.0, 3.0, 5.0, 10.0):
            V = mult * EJ
            e["ring_minus_connes_half_width"][f"{mult:g}"] = {
                "ideal": float(ring_halfwidth(V, L) - connes_halfwidth(V, c)[0]),
                "refined": float(ring_halfwidth(V, L) - connes_halfwidth(V, c, True)[0]),
                "m_J_over_sqrt_V": missing_levels_at_join(c) / math.sqrt(V),
            }
        out["cutoffs"][c] = e
        log(
            f"{c:5d}  {L:5.3f}  {xJ:8.4f}   {e['asymptotic_2_sqrt(c/pi)_(L+ln8-2)']:8.4f}    {e['ring_parabola_half_width_at_4pi_c']:8.4f}     {e['ratio_to_ring_at_4pi_c']:.4f}  {x2:8.4f}   {e['asymptotic_sqrt(2c/pi)_(L+ln4-2)']:8.4f}      {e['equal_width_energy_over_join']:.4f}                  {e['equal_count_energy_over_join']:.4f}"
        )
    out["constants"] = {"e^2/8": math.e**2 / 8.0, "e/2": math.e / 2.0, "ln8-2": math.log(8.0) - 2.0, "ln4-2": math.log(4.0) - 2.0, "2(1-ln2)": 2.0 * (1.0 - math.log(2.0))}
    log(f"for large c the equal-width energy tends to e^2/8 = {math.e**2 / 8:.4f} of 4 pi c and the equal-count energy to e/2 = {math.e / 2:.4f} of 4 pi c")
    log("overhang of the smooth model just above the join (the half-width first shrinks), ideal / refined:")
    for c in CUTOFFS:
        a, b = out["cutoffs"][c]["overhang_ideal"], out["cutoffs"][c]["overhang_refined"]
        log(f"  c={c:2d}: over {a['energy_range_above_join']:.2f} / {b['energy_range_above_join']:.2f} energy units ({a['in_ring_spacings']:.2f} / {b['in_ring_spacings']:.2f} ring spacings), depth in x {a['depth_in_x']:.4f} / {b['depth_in_x']:.4f}")
    log(f"constants: ln 8 - 2 = {math.log(8.0) - 2.0:.4f}, ln 4 - 2 = {math.log(4.0) - 2.0:.4f}, ln 2 = {math.log(2.0):.4f}, 1 - ln 2 = {1.0 - math.log(2.0):.4f}")
    log("swing time (2 pi x density of levels) of the zeta valley: at 2 pi c it is L, at 4 pi c it is L + ln 2:")
    log("  " + ",  ".join(f"c={c}: {out['cutoffs'][c]['swing_time_at_2pi_c']:.4f} and {out['cutoffs'][c]['swing_time_at_4pi_c']:.4f} (L = {out['cutoffs'][c]['L']:.4f})" for c in MAIN))
    log("shape above the join: half-width of the smooth Connes valley minus the ring parabola, at multiples of 4 pi c (ideal / refined):")
    for c in CUTOFFS:
        t = out["cutoffs"][c]["ring_minus_connes_half_width"]
        log(f"  c={c:2d}: " + ",  ".join(f"{k}x: {-v['ideal']:+.3f} / {-v['refined']:+.3f}" for k, v in t.items()))
    save_part("smooth", out)


# ----------------------------------------------------------------------------------------------
# part build (Q1): the valleys, with the project's dressing method (experiment 7)
# ----------------------------------------------------------------------------------------------
def level_lists(c: int) -> dict:
    """The lists of levels for cut-off c: Connes (kept), the same number of zeros, the same number of ring levels."""
    r = stored_run(c)
    keep = kept_levels(r["levels"], r["N"], r["spacing"])
    n = len(keep)
    lists = {"connes": keep, "zeta": load_zeros_float(100000)[:n].copy(), "ring": r["spacing"] * np.arange(1, n + 1)}
    if c in MAIN:
        lists["connes_all"] = r["levels"]  # with the eigenvalues made by the finite matrix
    if c == 13:
        try:
            big = kept_levels(levels_N480()[13], 480, r["spacing"])
            lists["connes_N480"] = big
            lists["zeta_N480"] = load_zeros_float(100000)[: len(big)].copy()
        except FileNotFoundError:
            pass
    return lists


def build_one(tag: str, E: np.ndarray, L_ring: float, h: float, box: float | None = None, check_all: bool = True) -> dict:
    path = VALLEYS / f"{tag}.npz"
    if path.exists():
        return json.loads(str(np.load(path)["meta"]))
    t0 = time.time()
    n = len(E)
    regular_top = E[-1]
    x_turn = max(float(smooth.x_of_V(regular_top)), float(ring_halfwidth(regular_top, L_ring)))
    gap = max(E[-1] - E[-2], 0.05)
    if box is None:
        box = x_turn + 14.0 / math.sqrt(gap) + 5.0
    x, V = dressing_valley_ode(E, box, h)
    t_build = time.time() - t0
    # check: the levels of the finished valley, by shooting (same grid; an independent solver is used in part compare)
    numbers = np.arange(1, n) if check_all else np.unique(np.concatenate([np.arange(1, 21), np.linspace(21, n - 21, 60).astype(int), np.arange(n - 20, n)]))
    g = np.diff(E)
    half = 0.45 * np.minimum(g[np.clip(numbers - 1, 0, n - 2)], g[np.clip(numbers - 2, 0, n - 2)])
    found = levels_by_shooting(V, h, numbers, E[numbers - 1], half_width=half, tol=1e-11)
    err = found - E[numbers - 1]
    meta = {
        "tag": tag,
        "levels": n,
        "bound_levels": n - 1,
        "top_level": float(E[-1]),
        "h": h,
        "box": box,
        "grid_points": int(len(x)),
        "saved_step": h * SAVE_EVERY,
        "levels_checked": int(len(numbers)),
        "max_abs_level_error": float(np.max(np.abs(err))),
        "flat_end": float(abs(V[-1] - E[-1])),
        "build_seconds": t_build,
        "check_seconds": time.time() - t0 - t_build,
    }
    np.savez_compressed(path, x=x[::SAVE_EVERY], V=V[::SAVE_EVERY], levels=E, checked=numbers, errors=err, meta=json.dumps(meta))
    return meta


def load_valley(tag: str) -> dict:
    d = np.load(VALLEYS / f"{tag}.npz")
    return {"x": d["x"], "V": d["V"], "levels": d["levels"], "meta": json.loads(str(d["meta"]))}


def part_build(cutoffs=CUTOFFS):
    log("\n=== part build (dressing method of experiment 7, zv.dress_ode) ===")
    out = {}
    for c in cutoffs:
        L = math.log(c)
        for name, E in level_lists(c).items():
            tag = f"c{c}_{name}"
            if name == "connes_all":
                # the last eigenvalues are far out (up to 32,947): finer grid, a box that only needs to hold the regular part
                keep = level_lists(c)["connes"]
                box = 1.3 * float(ring_halfwidth(keep[-1], L)) + 8.0
                meta = build_one(tag, E, L, h=5e-5, box=box, check_all=False)
            else:
                meta = build_one(tag, E, L, h=H_GRID)
            out[tag] = meta
            log(
                f"{tag:16s} {meta['levels']:4d} levels, top {meta['top_level']:9.2f}, {meta['grid_points']:8d} points, built in {meta['build_seconds']:5.1f} s, "
                f"{meta['levels_checked']:3d} levels checked: largest error {meta['max_abs_level_error']:.1e}, distance from the top level at the end of the box {meta['flat_end']:.1e}"
            )
    save_part("build", out)


# ----------------------------------------------------------------------------------------------
# part compare (Q1, and the test of Q2): the shapes
# ----------------------------------------------------------------------------------------------
BLURS = (0.1, 0.3)  # widths (in x) of the Gaussian average; 0.3 is the main one
JOIN_MULTIPLES = (0.25, 0.5, 0.75, 0.9, 1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 3.0, 5.0)


def blur(V: np.ndarray, sigma: float, step: float) -> np.ndarray:
    """Average over a width sigma in x (Gaussian). The valley is even in x and the grid starts at x = 0."""
    return gaussian_filter1d(V, sigma / step, mode="mirror", truncate=5.0)


def halfwidth_of(x: np.ndarray, B: np.ndarray, Vq: np.ndarray) -> np.ndarray:
    """Half-width x at the energies Vq of a (blurred) valley B(x); B is made non-decreasing first."""
    Bm = np.maximum.accumulate(B) + 1e-11 * np.arange(len(B))
    return np.interp(Vq, Bm, x)


def first_lasting(Vq, bad, lasting):
    """Smallest Vq[i] from which `bad` stays true for at least `lasting` energy units (None if never)."""
    k = max(1, int(round(lasting / (Vq[1] - Vq[0]))))
    run = np.convolve(bad.astype(float), np.ones(k), mode="valid")
    hit = np.nonzero(run >= k - 0.5)[0]
    return float(Vq[hit[0]]) if len(hit) else None


def rms(v) -> float:
    return float(np.sqrt(np.mean(np.asarray(v, dtype=float) ** 2)))


def independent_levels(x, V, E, dx):
    """Levels of a stored valley with the sinc matrix solver on its own grid (zv.solver)."""
    import gc

    sol = Solver(int(x[-1] / dx) - 1, dx)
    lev = sol.levels(CubicSpline(x, V)(sol.x), len(E) - 1)
    size = sol.n
    del sol
    gc.collect()
    return float(np.max(np.abs(lev - E[:-1]))), size


def part_compare():
    log("\n=== part compare (Q1 and the test of Q2) ===")
    out = {"blur_widths": list(BLURS), "cutoffs": {}}
    for c in CUTOFFS:
        L, EJ = math.log(c), 4.0 * math.pi * c
        C, Z, R = (load_valley(f"c{c}_{k}") for k in ("connes", "zeta", "ring"))
        n = min(len(C["x"]), len(Z["x"]), len(R["x"]))
        x = C["x"][:n]
        step = float(x[1] - x[0])
        VC, VZ, VR = C["V"][:n], Z["V"][:n], R["V"][:n]
        top = min(C["meta"]["top_level"], Z["meta"]["top_level"], R["meta"]["top_level"])
        V_lim = 0.9 * top  # stay below the top level of every list
        xJ = float(smooth.x_of_V(EJ))
        e = {"join": EJ, "x_join_smooth": xJ, "levels_per_list": int(len(C["levels"])), "compared_up_to_energy": V_lim, "compared_up_to_over_join": V_lim / EJ, "blur": {}}
        Vs = smooth.V_of_x_fast(np.maximum(x, 1e-9))  # smooth zeta valley (Wu-Sprung)
        inside = Vs < V_lim
        for sigma in BLURS:
            BC, BZ, BR = blur(VC, sigma, step), blur(VZ, sigma, step), blur(VR, sigma, step)
            Vq = np.arange(20.0, V_lim, 0.05)
            xC, xZ, xR = halfwidth_of(x, BC, Vq), halfwidth_of(x, BZ, Vq), halfwidth_of(x, BR, Vq)
            b = {
                "share_of_grid_where_blurred_connes_valley_is_not_rising": float(np.mean(np.diff(BC[inside]) < 0)),
                "zeta_valley_minus_wu_sprung_formula_rms_x": rms(xZ - smooth.x_of_V(Vq)),
                "ring_valley_minus_parabola_rms_x": rms(xR - ring_halfwidth(Vq, L)),
            }
            lo, hi = Vq < 0.95 * EJ, Vq > 1.05 * EJ
            d = xC - xZ
            b["connes_minus_zeta_below_join_rms_x"] = rms(d[lo])
            b["connes_minus_zeta_below_join_max_x"] = float(np.max(np.abs(d[lo])))
            if hi.sum() > 10:
                b["connes_minus_ideal_formula_above_join_rms_x"] = rms(xC[hi] - connes_halfwidth(Vq[hi], c))
                b["connes_minus_refined_formula_above_join_rms_x"] = rms(xC[hi] - connes_halfwidth(Vq[hi], c, True))
                b["connes_minus_zeta_formula_above_join_rms_x"] = rms(xC[hi] - smooth.x_of_V(Vq[hi]))
                b["connes_minus_ring_parabola_above_join_rms_x"] = rms(xC[hi] - ring_halfwidth(Vq[hi], L))
            # where the Connes valley leaves the zeta valley: the difference of the half-widths passes a
            # threshold and stays above it for at least 5% of 4 pi c
            b["separation"] = {}
            for thr in (0.02, 0.05, 0.1):
                Es = first_lasting(Vq, np.abs(d) > thr, 0.05 * EJ)
                if Es is not None:
                    b["separation"][f"{thr:g}"] = {"energy": Es, "energy_over_join": Es / EJ, "x": float(np.interp(Es, Vq, xZ)), "x_over_x_join": float(np.interp(Es, Vq, xZ)) / xJ}
            # where it comes close to the ring parabola again (difference of half-widths, in units of the half-width)
            b["table"] = {}
            for mult in JOIN_MULTIPLES:
                V = mult * EJ
                if Vq[0] <= V <= Vq[-1]:
                    row = {
                        "x_connes": float(np.interp(V, Vq, xC)),
                        "x_zeta": float(np.interp(V, Vq, xZ)),
                        "x_ring_built": float(np.interp(V, Vq, xR)),
                        "x_ring_parabola": float(ring_halfwidth(V, L)),
                        "x_zeta_formula": float(smooth.x_of_V(V)),
                        "x_connes_ideal_formula": float(connes_halfwidth(V, c)[0]),
                        "x_connes_refined_formula": float(connes_halfwidth(V, c, True)[0]),
                    }
                    b["table"][f"{mult:g}"] = row
            # the same at fixed x: difference of the blurred valleys, in energy units
            b["energy_difference_at_x_over_x_join"] = {}
            for f in (0.5, 0.8, 0.9, 0.95, 1.0, 1.05, 1.1, 1.2, 1.5):
                i = int(round(f * xJ / step))
                if i < n and Vs[i] < V_lim:
                    b["energy_difference_at_x_over_x_join"][f"{f:g}"] = {"connes_minus_zeta": float(BC[i] - BZ[i]), "connes_minus_ring_parabola": float(BC[i] - ring_parabola(x[i], L)), "zeta_minus_ring_parabola": float(BZ[i] - ring_parabola(x[i], L))}
            e["blur"][f"{sigma:g}"] = b
            if sigma == 0.3:
                np.savez_compressed(PARTS / f"halfwidths_c{c}.npz", Vq=Vq, xC=xC, xZ=xZ, xR=xR)
        # without blur: the raw difference, in bands of x / x_join
        e["raw_difference_connes_minus_zeta_rms"] = {}
        for lo_f, hi_f in ((0.1, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 1.05), (1.05, 1.2), (1.2, 1.5)):
            band = (x >= lo_f * xJ) & (x < hi_f * xJ) & inside
            if band.sum() > 100:
                e["raw_difference_connes_minus_zeta_rms"][f"{lo_f:g}-{hi_f:g}"] = {"difference": rms(VC[band] - VZ[band]), "wiggle_of_zeta_valley": float(np.std(VZ[band] - Vs[band]))}
        out["cutoffs"][c] = e
        m = e["blur"]["0.3"]
        sep = m["separation"]
        log(
            f"c={c:2d}: compared up to {V_lim / EJ:.2f} x 4pi c; blur 0.3: zeta valley follows the Wu-Sprung formula to {m['zeta_valley_minus_wu_sprung_formula_rms_x']:.4f} in x, ring valley follows the parabola to {m['ring_valley_minus_parabola_rms_x']:.4f}; "
            f"Connes - zeta below the join: rms {m['connes_minus_zeta_below_join_rms_x']:.4f}, max {m['connes_minus_zeta_below_join_max_x']:.4f}"
        )
        log("       they separate (half-widths differ by more than 0.02 / 0.05 / 0.1) at E/4pi c = " + " / ".join(f"{sep[k]['energy_over_join']:.3f}" if k in sep else "-" for k in ("0.02", "0.05", "0.1")) + "   at x/x_join = " + " / ".join(f"{sep[k]['x_over_x_join']:.3f}" if k in sep else "-" for k in ("0.02", "0.05", "0.1")))
        if "connes_minus_ideal_formula_above_join_rms_x" in m:
            log(
                f"       above the join (rms distance in x): to the ideal formula {m['connes_minus_ideal_formula_above_join_rms_x']:.4f}, to the refined formula {m['connes_minus_refined_formula_above_join_rms_x']:.4f}, "
                f"to the zeta valley {m['connes_minus_zeta_formula_above_join_rms_x']:.4f}, to the ring parabola {m['connes_minus_ring_parabola_above_join_rms_x']:.4f}"
            )

    # ---- tables for the three main cut-offs (blur 0.3)
    for c in MAIN:
        b = out["cutoffs"][c]["blur"]["0.3"]
        log(f"\nc={c}: half-width x of the blurred valleys at the height V (join at 4pi c = {4.0 * math.pi * c:.1f})")
        log("  V/4pi c   Connes   true zeros   ring parabola   Connes - zeros   Connes - ring parabola")
        for mult, row in b["table"].items():
            row["connes_minus_zeta"] = row["x_connes"] - row["x_zeta"]
            row["connes_minus_ring_parabola"] = row["x_connes"] - row["x_ring_parabola"]
            log(f"  {float(mult):6.2f}  {row['x_connes']:8.3f}  {row['x_zeta']:8.3f}      {row['x_ring_parabola']:8.3f}        {row['connes_minus_zeta']:+8.3f}         {row['connes_minus_ring_parabola']:+8.3f}")
        ed = b["energy_difference_at_x_over_x_join"]
        log("  the same at a fixed place x (x_join = half-width of the zeta valley at 4pi c): height of the Connes valley minus height of the zeta valley")
        log("  " + ",  ".join(f"x/x_join {k}: {v['connes_minus_zeta']:+.2f}" for k, v in ed.items()))

    # ---- checks on the three main valleys
    out["checks"] = {}
    for c in MAIN:
        L, EJ = math.log(c), 4.0 * math.pi * c
        C = load_valley(f"c{c}_connes")
        chk = {}
        dx = 0.035  # pi/dx = 90, 3.1 times the largest wavenumber sqrt(top level) or more; keeps the matrices small (memory)
        err, size = independent_levels(C["x"], C["V"], C["levels"], dx)
        chk["independent_solver"] = {"grid_step": dx, "matrix_size": size, "max_abs_level_error": err}
        log(f"c={c:2d}: independent solver (sinc matrix, step {dx}, size {size}): all {len(C['levels']) - 1} bound levels of the Connes valley to {err:.1e}")
        # the valley built from ALL stored eigenvalues (with those made by the finite matrix)
        A = load_valley(f"c{c}_connes_all")
        xa, VA = A["x"], A["V"]
        topk, topa = C["meta"]["top_level"], A["meta"]["top_level"]
        i_min = int(np.argmin(VA))
        reach = xa[np.nonzero(VA < 0.99 * topa)[0][-1]]  # beyond this x the valley is flat at its top level
        chk["all_eigenvalues"] = {
            "levels_all": int(len(A["levels"])),
            "levels_kept": int(len(C["levels"])),
            "top_all": topa,
            "top_kept": topk,
            "levels_checked": A["meta"]["levels_checked"],
            "max_abs_level_error": A["meta"]["max_abs_level_error"],
            "V_at_centre": float(VA[0]),
            "lowest_V": float(VA[i_min]),
            "x_of_lowest_V": float(xa[i_min]),
            "highest_V_inside_x_below_2": float(VA[xa < 2.0].max()),
            "x_where_it_reaches_0.99_of_its_top": float(reach),
            "kept_valley_V_at_centre": float(C["V"][0]),
            "kept_valley_lowest_V": float(C["V"].min()),
            "kept_valley_half_width_at_0.9_of_its_top": float(halfwidth_of(C["x"], blur(C["V"], 0.3, float(C["x"][1] - C["x"][0])), np.array([0.9 * topk]))[0]),
        }
        w = chk["all_eigenvalues"]
        log(
            f"c={c:2d}: valley from ALL {w['levels_all']} stored eigenvalues (top level {topa:.0f}): {w['levels_checked']} levels checked to {w['max_abs_level_error']:.1e}; "
            f"V at the centre {w['V_at_centre']:.0f}, lowest V {w['lowest_V']:.0f} at x = {w['x_of_lowest_V']:.2f}, highest V for x < 2: {w['highest_V_inside_x_below_2']:.0f}, flat at its top level from x = {w['x_where_it_reaches_0.99_of_its_top']:.1f} on"
        )
        log(f"       (the valley from the {w['levels_kept']} kept levels: V at the centre {w['kept_valley_V_at_centre']:.1f}, lowest V {w['kept_valley_lowest_V']:.1f}, half-width {w['kept_valley_half_width_at_0.9_of_its_top']:.1f} at 0.9 of its top level {topk:.0f})")
        out["checks"][c] = chk
    # the c = 13 valley from the doubled matrix (N = 480): the same below, and a longer view above the join
    if (VALLEYS / "c13_connes_N480.npz").exists():
        c, L, EJ = 13, math.log(13), 4.0 * math.pi * 13
        A, B, Zb = load_valley("c13_connes_N480"), load_valley("c13_connes"), load_valley("c13_zeta_N480")
        n = min(len(A["x"]), len(B["x"]))
        x = A["x"][:n]
        step = float(x[1] - x[0])
        Vs = smooth.V_of_x_fast(np.maximum(x, 1e-9))
        BA, BB = blur(A["V"][:n], 0.3, step), blur(B["V"][:n], 0.3, step)
        chk = {"levels_N480": int(len(A["levels"])), "top_N480": A["meta"]["top_level"], "difference_to_N240_valley_blur_0.3_by_band_of_E_over_join": {}}
        for lo_f, hi_f in ((0.1, 0.9), (0.9, 1.5), (1.5, 2.5), (2.5, 3.2)):
            band = (BB >= lo_f * EJ) & (BB < hi_f * EJ)
            if band.sum() > 10:
                chk["difference_to_N240_valley_blur_0.3_by_band_of_E_over_join"][f"{lo_f:g}-{hi_f:g}"] = rms(BA[band] - BB[band])
        V_lim = 0.9 * min(A["meta"]["top_level"], Zb["meta"]["top_level"])
        nz = min(len(A["x"]), len(Zb["x"]))
        Vq = np.arange(20.0, 0.9 * A["meta"]["top_level"], 0.05)
        xC = halfwidth_of(A["x"], blur(A["V"], 0.3, step), Vq)
        xZ = halfwidth_of(Zb["x"], blur(Zb["V"], 0.3, step), Vq)
        chk["table"] = {}
        for mult in JOIN_MULTIPLES + (4.0, 6.0):
            V = mult * EJ
            if V <= Vq[-1]:
                chk["table"][f"{mult:g}"] = {
                    "x_connes": float(np.interp(V, Vq, xC)),
                    "x_zeta": float(np.interp(V, Vq, xZ)) if V < V_lim else None,
                    "x_ring_parabola": float(ring_halfwidth(V, L)),
                    "x_connes_ideal_formula": float(connes_halfwidth(V, c)[0]),
                    "x_connes_refined_formula": float(connes_halfwidth(V, c, True)[0]),
                    "x_zeta_formula": float(smooth.x_of_V(V)),
                }
        hi = Vq > 1.05 * EJ
        chk["above_join_rms_x"] = {
            "to_ideal_formula": rms(xC[hi] - connes_halfwidth(Vq[hi], c)),
            "to_refined_formula": rms(xC[hi] - connes_halfwidth(Vq[hi], c, True)),
            "to_ring_parabola": rms(xC[hi] - ring_halfwidth(Vq[hi], L)),
            "to_zeta_formula": rms(xC[hi] - smooth.x_of_V(Vq[hi])),
            "range_over_join": [1.05, float(Vq[-1] / EJ)],
        }
        np.savez_compressed(PARTS / "halfwidths_c13_N480.npz", Vq=Vq, xC=xC, xZ=xZ)
        out["checks"]["c13_N480"] = chk
        log("\nc=13, matrix 480: half-width x of the blurred Connes valley far above the join, against the ring parabola and the two closed forms")
        log("  V/4pi c   Connes   ring parabola   Connes - parabola   refined formula - parabola   ideal formula - parabola")
        for mult, row in chk["table"].items():
            row["connes_minus_ring_parabola"] = row["x_connes"] - row["x_ring_parabola"]
            row["refined_formula_minus_ring_parabola"] = row["x_connes_refined_formula"] - row["x_ring_parabola"]
            row["ideal_formula_minus_ring_parabola"] = row["x_connes_ideal_formula"] - row["x_ring_parabola"]
            log(f"  {float(mult):6.2f}  {row['x_connes']:8.3f}   {row['x_ring_parabola']:8.3f}         {row['connes_minus_ring_parabola']:+8.3f}            {row['refined_formula_minus_ring_parabola']:+8.3f}                  {row['ideal_formula_minus_ring_parabola']:+8.3f}")
        log("c=13, matrix 480: difference to the valley of the stored list (blur 0.3), by band of E/4pi c: " + ", ".join(f"{k}: {v:.3f}" for k, v in chk["difference_to_N240_valley_blur_0.3_by_band_of_E_over_join"].items()))
        a = chk["above_join_rms_x"]
        log(f"       above the join up to {a['range_over_join'][1]:.1f} x 4pi c, rms distance in x: ideal formula {a['to_ideal_formula']:.4f}, refined formula {a['to_refined_formula']:.4f}, ring parabola {a['to_ring_parabola']:.4f}, zeta formula {a['to_zeta_formula']:.4f}")
    # does the point where the two valleys part scale like 4 pi c?  Two fits over the seven cut-offs (blur 0.3):
    #   energy of parting  ~  A c^p          (a join at 4 pi c means p = 1, A = 4 pi = 12.57)
    #   1 - energy / 4 pi c  ~  c^(-q)       (the relative width of the zone below the join)
    out["join_scaling_of_the_valley"] = {}
    for thr in ("0.02", "0.05", "0.1"):
        cs, Es = [], []
        for c in CUTOFFS:
            sep = out["cutoffs"][c]["blur"]["0.3"]["separation"].get(thr)
            if sep:
                cs.append(float(c))
                Es.append(sep["energy"])
        cs, Es = np.array(cs), np.array(Es)
        fit_E = np.polyfit(np.log(cs), np.log(Es), 1)
        zone = 1.0 - Es / (4.0 * math.pi * cs)
        big = cs >= 13
        fit_zone = np.polyfit(np.log(cs[big]), np.log(zone[big]), 1)
        out["join_scaling_of_the_valley"][thr] = {
            "cutoffs": [int(v) for v in cs],
            "energy_of_parting": [float(v) for v in Es],
            "energy_over_join": [float(v) for v in Es / (4.0 * math.pi * cs)],
            "fit_energy_power_of_c": float(fit_E[0]),
            "fit_energy_prefactor": float(math.exp(fit_E[1])),
            "zone_1_minus_ratio": [float(v) for v in zone],
            "fit_zone_power_of_c_for_c_from_13": float(fit_zone[0]),
        }
        log(
            f"valleys part by more than {thr} in x at E/4pi c = " + ", ".join(f"{v:.3f}" for v in Es / (4.0 * math.pi * cs)) + f"  (c = {', '.join(str(int(v)) for v in cs)});"
            f" fit E = {math.exp(fit_E[1]):.2f} c^{fit_E[0]:.3f} (4 pi = {4.0 * math.pi:.2f}); zone 1 - E/4pi c ~ c^{fit_zone[0]:+.2f} for c = 13..50"
        )
    save_part("compare", out)


# ----------------------------------------------------------------------------------------------
# part wiggle (Q3): the fine structure
# ----------------------------------------------------------------------------------------------
FINE = 0.5  # the fine structure of a valley is the valley minus its average over this width in x
X_BANDS = ((0.1, 0.5), (0.5, 0.8), (0.8, 0.95), (0.95, 1.05), (1.05, 1.2), (1.2, 1.5), (1.5, 2.0))


def spectrum_on_stretch(x, W, lo, hi):
    """Power spectrum of W on the stretch lo <= x <= hi (Hann window). Returns wavenumber q and power."""
    sel = (x >= lo) & (x <= hi)
    w = W[sel] - W[sel].mean()
    step = float(x[1] - x[0])
    win = np.hanning(len(w))
    P = np.abs(np.fft.rfft(w * win)) ** 2 / np.sum(win**2)
    q = TWO_PI * np.fft.rfftfreq(len(w), step)
    return q, P


def part_wiggle():
    log("\n=== part wiggle (Q3) ===")
    zeros = load_zeros_float(100000)
    out = {"fine_structure_width": FINE, "cutoffs": {}, "baseline_two_zeta_valleys": {}}
    for c in CUTOFFS:
        r = stored_run(c)
        L, EJ, sp = r["L"], r["join"], r["spacing"]
        C, Z = load_valley(f"c{c}_connes"), load_valley(f"c{c}_zeta")
        n = min(len(C["x"]), len(Z["x"]))
        x = C["x"][:n]
        step = float(x[1] - x[0])
        VC, VZ = C["V"][:n], Z["V"][:n]
        Vs = smooth.V_of_x_fast(np.maximum(x, 1e-9))
        xJ = float(smooth.x_of_V(EJ))
        V_lim = 0.9 * min(C["meta"]["top_level"], Z["meta"]["top_level"])
        inside = Vs < V_lim
        e = {}
        # (a) the levels: shift from the smooth count, in units of the local mean gap
        E = C["levels"]
        nn = np.arange(1, len(E) + 1)
        zz = zeros[: len(E)]
        below = (E > 0.3 * EJ) & (E < 0.9 * EJ)
        sC = zeta_count(E) - (nn - 0.5)
        sZ = zeta_count(zz) - (nn - 0.5)
        e["level_shifts_in_mean_gaps"] = {"below_join_0.3_to_0.9": {"connes_rms": rms(sC[below] - sC[below].mean()), "zeta_rms": rms(sZ[below] - sZ[below].mean()), "difference_rms": rms(sC[below] - sZ[below]), "levels": int(below.sum())}}
        sel = (E > 1.05 * EJ) & (E < 0.9 * r["N"] * sp)
        if sel.sum() >= 12:
            mk = E[sel] / sp - nn[sel]
            _, fit = trend_above_join(E[sel], mk)
            e["level_shifts_in_mean_gaps"]["above_join_1.05_to_0.9_of_top"] = {"connes_fast_part_rms": float(np.std(mk - fit)), "levels": int(sel.sum())}
        # (b) fine structure of the two valleys along x
        FC, FZ = VC - blur(VC, FINE, step), VZ - blur(VZ, FINE, step)
        e["fine_structure_by_band_of_x_over_x_join"] = {}
        for lo_f, hi_f in X_BANDS:
            band = (x >= lo_f * xJ) & (x < hi_f * xJ) & inside
            if band.sum() > 200:
                e["fine_structure_by_band_of_x_over_x_join"][f"{lo_f:g}-{hi_f:g}"] = {
                    "connes_rms": rms(FC[band]),
                    "zeta_rms": rms(FZ[band]),
                    "ratio": rms(FC[band]) / rms(FZ[band]),
                    "correlation": float(np.corrcoef(FC[band], FZ[band])[0, 1]),
                }
        # (c) spectrum of the wiggle on a fixed stretch well inside the join
        lo, hi = 2.0, min(10.0, 0.75 * xJ)
        if hi > lo + 2.0:
            q, PC = spectrum_on_stretch(x, VC - Vs, lo, hi)
            _, PZ = spectrum_on_stretch(x, VZ - Vs, lo, hi)
            _, PD = spectrum_on_stretch(x, VC - VZ, lo, hi)
            V_lo, V_hi = float(np.interp(lo, x, Vs)), float(np.interp(hi, x, Vs))
            q_join = (2.0 * math.sqrt(EJ - V_hi), 2.0 * math.sqrt(EJ - V_lo))  # the join seen as a wavenumber, at the two ends of the stretch
            q_top = 2.0 * math.sqrt(V_lim - V_lo)
            low = (q > 1.0) & (q < 0.8 * q_join[0])
            high = (q > 1.1 * q_join[1]) & (q < 0.9 * q_top)
            sp_out = {
                "stretch": [lo, hi],
                "join_as_wavenumber": list(q_join),
                "below_0.8_of_join_wavenumber": {"power_of_difference_over_power_of_zeta_wiggle": float(PD[low].sum() / PZ[low].sum()), "connes_over_zeta_power": float(PC[low].sum() / PZ[low].sum())},
            }
            if high.sum() > 3:
                sp_out["above_1.1_of_join_wavenumber"] = {"connes_over_zeta_power": float(PC[high].sum() / PZ[high].sum()), "wavenumbers": [float(q[high][0]), float(q[high][-1])]}
            e["spectrum"] = sp_out
            if c in MAIN:
                np.savez_compressed(PARTS / f"spectrum_c{c}.npz", q=q, PC=PC, PZ=PZ, PD=PD)
            # (d) blurred valleys on the same stretch
            e["blurred_difference_on_stretch"] = {}
            st = (x >= lo) & (x <= hi)
            for sigma in (0.05, 0.1, 0.2):
                bd = blur(VC - VZ, sigma, step)[st]
                bw = blur(VZ - Vs, sigma, step)[st]
                e["blurred_difference_on_stretch"][f"{sigma:g}"] = {"difference_rms": rms(bd), "zeta_wiggle_rms": float(np.std(bw)), "ratio": rms(bd) / float(np.std(bw))}
        if c in MAIN:
            # profile for the figure: rms of the fine structure in sliding windows of width 1 in x
            k = int(round(1.0 / step))
            box = np.ones(k) / k
            prof_C = np.sqrt(np.convolve(FC**2, box, mode="same"))
            prof_Z = np.sqrt(np.convolve(FZ**2, box, mode="same"))
            keep = inside & (x > 0.5)
            np.savez_compressed(PARTS / f"profile_c{c}.npz", x=x[keep][::50], C=prof_C[keep][::50], Z=prof_Z[keep][::50], xJ=xJ)
        out["cutoffs"][c] = e
        fs = e["fine_structure_by_band_of_x_over_x_join"]
        ls = e["level_shifts_in_mean_gaps"]
        log(f"c={c:2d}: level shifts below the join: Connes {ls['below_join_0.3_to_0.9']['connes_rms']:.3f}, zeta {ls['below_join_0.3_to_0.9']['zeta_rms']:.3f}, difference {ls['below_join_0.3_to_0.9']['difference_rms']:.1e}" + (f"; above the join (fast part): {ls['above_join_1.05_to_0.9_of_top']['connes_fast_part_rms']:.3f}" if "above_join_1.05_to_0.9_of_top" in ls else ""))
        log("       fine structure of the valley, Connes / zeta (ratio; correlation) by band of x/x_join: " + "; ".join(f"{k}: {v['connes_rms']:.2f} / {v['zeta_rms']:.2f} ({v['ratio']:.2f}; {v['correlation']:+.2f})" for k, v in fs.items()))
        if "spectrum" in e:
            s_ = e["spectrum"]
            log(
                f"       spectrum on x = {s_['stretch'][0]:g} to {s_['stretch'][1]:.2f}: join at wavenumber {s_['join_as_wavenumber'][0]:.1f} to {s_['join_as_wavenumber'][1]:.1f}; below 0.8 of it the difference holds {s_['below_0.8_of_join_wavenumber']['power_of_difference_over_power_of_zeta_wiggle']:.1e} of the power of the zeta wiggle"
                + (f"; above 1.1 of it the Connes valley has {s_['above_1.1_of_join_wavenumber']['connes_over_zeta_power']:.3f} of the power of the zeta valley" if "above_1.1_of_join_wavenumber" in s_ else "")
            )
            log("       blurred difference Connes - zeta over blurred zeta wiggle on the stretch: " + ", ".join(f"blur {k}: {v['ratio']:.4f}" for k, v in e["blurred_difference_on_stretch"].items()))
    # baseline: two zeta valleys built from different numbers of zeros differ in the same way (experiment 7)
    for a, b in ((20, 30), (40, 50), (30, 50)):
        A, B = load_valley(f"c{a}_zeta"), load_valley(f"c{b}_zeta")
        n = min(len(A["x"]), len(B["x"]))
        x = A["x"][:n]
        step = float(x[1] - x[0])
        Vs = smooth.V_of_x_fast(np.maximum(x, 1e-9))
        st = (x >= 2.0) & (x <= 10.0)
        row = {"zeros": [int(len(A["levels"])), int(len(B["levels"]))], "top_of_smaller": A["meta"]["top_level"]}
        for sigma in (0.05, 0.1, 0.2):
            bd = blur(A["V"][:n] - B["V"][:n], sigma, step)[st]
            bw = blur(B["V"][:n] - Vs, sigma, step)[st]
            row[f"{sigma:g}"] = rms(bd) / float(np.std(bw))
        out["baseline_two_zeta_valleys"][f"{len(A['levels'])}_vs_{len(B['levels'])}"] = row
        log(f"baseline: zeta valleys from {row['zeros'][0]} and {row['zeros'][1]} zeros, x = 2 to 10, blurred difference over blurred wiggle: " + ", ".join(f"blur {k}: {row[k]:.4f}" for k in ("0.05", "0.1", "0.2")))
    save_part("wiggle", out)


# ----------------------------------------------------------------------------------------------
# part noise (Q4): the valley when the environment is noisy (systems of experiment 21, c = 13)
# ----------------------------------------------------------------------------------------------
NOISE_ETAS = (1e-40, 1e-30, 1e-20, 1e-12, 1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 0.1, 1.0)
NOISE_SEEDS = tuple(range(1, 9))  # the seeds of experiment 21


def position_between(E, L: float, V_range, h: float = H_GRID):
    """Build the valley of the levels E and say where it lies between the zeta valley (0) and the ring parabola (1).

    The half-width x(V) of the blurred valley (width 0.3) is compared, for V in V_range, with the
    Wu-Sprung formula x_z and with the ring parabola x_r. Returned: p = <(x - x_z)(x_r - x_z)> / <(x_r - x_z)^2>
    and the rms distances to the two curves.
    """
    box = float(ring_halfwidth(E[-1], L)) + 14.0 / math.sqrt(max(E[-1] - E[-2], 0.05)) + 5.0
    x, V = dressing_valley_ode(np.asarray(E, dtype=float), box, h)
    x, V = x[::SAVE_EVERY], V[::SAVE_EVERY]
    Vq = np.arange(V_range[0], V_range[1], 0.05)
    xv = halfwidth_of(x, blur(V, 0.3, h * SAVE_EVERY), Vq)
    xz, xr = np.array(smooth.x_of_V(Vq)), ring_halfwidth(Vq, L)
    p = float(np.sum((xv - xz) * (xr - xz)) / np.sum((xr - xz) ** 2))
    return p, rms(xv - xz), rms(xv - xr), (Vq, xv)


def part_noise():
    """Uses the code of experiment 21 for 90 small solves (matrix size 80, about 2 s each, about 110 MB)."""
    sys.path.insert(0, str(RESULTS.parent / "experiments"))
    import exp21_environment as e21
    from zv import ccm_general as cg

    log("\n=== part noise (Q4), c = 13, matrix size 80 ===")
    c = 13
    L, EJ = math.log(c), 4.0 * math.pi * c
    sp = TWO_PI / L
    top_mode = e21.SIZE[c] * sp
    V_range = (15.0, 0.9 * EJ)  # below the join, so that the exact system is the zeta valley there
    out = {"c": c, "matrix_size": e21.SIZE[c], "energy_range_compared": list(V_range), "what_p_means": "0 = zeta valley (Wu-Sprung formula), 1 = ring parabola", "systems": {}}
    curves = {}

    def one(lines):
        E = np.array(sorted(v for v in lines if v <= top_mode))
        p, dz, dr, curve = position_between(E, L, V_range)
        return {"p": p, "rms_x_to_zeta_valley": dz, "rms_x_to_ring_parabola": dr, "levels": int(len(E)), "levels_below_0.9_join": int((E < V_range[1]).sum())}, curve

    ref = {"zeta_zeros_below_0.9_join": int((load_zeros_float(100000) < V_range[1]).sum()), "ring_levels_below_0.9_join": V_range[1] / sp}
    out["reference_counts"] = ref
    # pure lists, for scale
    n_ref = int(top_mode / sp)
    out["systems"]["true_zeros_alone"], curves["zeros"] = one(load_zeros_float(100000)[:78])
    out["systems"]["ring_ladder_alone"], curves["ring"] = one(sp * np.arange(1, n_ref + 1))
    res = e21.solve(cg.zeta_spec(), c)
    out["systems"]["exact"], curves["exact"] = one(res["lines"])
    res = e21.solve(cg.LSpec("no_primes", 0, 1, 1, lambda cutoff: []), c)
    out["systems"]["no_primes"], curves["no_primes"] = one(res["lines"])
    out["systems"]["no_primes"]["lowest_even_energy"] = res["lowest_even"]
    for k in ("true_zeros_alone", "ring_ladder_alone", "exact", "no_primes"):
        v = out["systems"][k]
        log(f"{k:22s}: p = {v['p']:+.3f}   distance in x to the zeta valley {v['rms_x_to_zeta_valley']:.3f}, to the ring parabola {v['rms_x_to_ring_parabola']:.3f}   levels below 0.9 x 4pi c: {v['levels_below_0.9_join']}")
    log(f"(for scale: {ref['zeta_zeros_below_0.9_join']} zeta zeros and {ref['ring_levels_below_0.9_join']:.1f} ring levels lie below 0.9 x 4pi c)")
    # prime weights with random relative errors of size eta (the "strength" disorder of experiment 21)
    out["systems"]["weights_with_errors"] = {}
    for eta in NOISE_ETAS:
        rows = []
        for seed in NOISE_SEEDS:
            res = e21.solve(e21.noisy_spec("strength", eta, seed), c)
            row, curve = one(res["lines"])
            row["seed"] = seed
            row["lowest_even_energy"] = res["lowest_even"]
            rows.append(row)
            if seed == 1:
                curves[f"eta_{eta:g}"] = curve
        ps = np.array([r_["p"] for r_ in rows])
        cnt = np.array([r_["levels_below_0.9_join"] for r_ in rows])
        out["systems"]["weights_with_errors"][f"{eta:g}"] = {"p_mean": float(ps.mean()), "p_std": float(ps.std()), "p_min": float(ps.min()), "p_max": float(ps.max()), "levels_below_0.9_join_mean": float(cnt.mean()), "draws": rows}
        log(f"weights with errors {eta:7.0e}: p = {ps.mean():+.3f} +- {ps.std():.3f} (8 draws, {ps.min():+.3f} to {ps.max():+.3f}); levels below 0.9 x 4pi c: {cnt.mean():.1f}")
    # random primes (Cramer model): the lines stored by experiment 21
    stored = [d for d in json.loads((RESULTS / "exp21" / "cramer_lines.json").read_text()) if d["c"] == c]
    rows = []
    for d in stored:
        row, curve = one(d["lines"])
        row["seed"] = d["seed"]
        rows.append(row)
        if d["seed"] == 1:
            curves["cramer_1"] = curve
    ps = np.array([r_["p"] for r_ in rows])
    cnt = np.array([r_["levels_below_0.9_join"] for r_ in rows])
    out["systems"]["random_primes"] = {"draws_used": len(rows), "p_mean": float(ps.mean()), "p_std": float(ps.std()), "p_min": float(ps.min()), "p_max": float(ps.max()), "levels_below_0.9_join_mean": float(cnt.mean()), "draws": rows}
    log(f"random primes (stored lines, {len(rows)} draws): p = {ps.mean():+.3f} +- {ps.std():.3f} ({ps.min():+.3f} to {ps.max():+.3f}); levels below 0.9 x 4pi c: {cnt.mean():.1f}")
    np.savez_compressed(PARTS / "noise_curves.npz", **{f"{k}_V": v[0] for k, v in curves.items()}, **{f"{k}_x": v[1] for k, v in curves.items()})
    save_part("noise", out)


# ----------------------------------------------------------------------------------------------
# part figures
# ----------------------------------------------------------------------------------------------
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"  # Connes object, true zeros, ring (fixed in all panels)
INK, INK_2, GRID_C = "#191919", "#666666", "#e6e6e6"
RAMP7 = ["#9cc6f5", "#6aabf1", "#338ced", "#257de0", "#1b64be", "#0f4a96", "#0a2f66"]  # one hue, light to dark: cut-off 5 ... 50


def _style():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update(
        {
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial", "DejaVu Sans"],
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "legend.fontsize": 8,
            "text.color": INK,
            "axes.labelcolor": INK_2,
            "axes.edgecolor": "#bdbdbd",
            "axes.linewidth": 0.6,
            "xtick.color": INK_2,
            "ytick.color": INK_2,
            "xtick.major.size": 2.5,
            "ytick.major.size": 2.5,
            "axes.grid": True,
            "grid.color": GRID_C,
            "grid.linewidth": 0.6,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "lines.linewidth": 1.1,
            "legend.frameon": False,
            "axes.axisbelow": True,
            "savefig.dpi": 200,
            "savefig.bbox": "tight",
            "mathtext.default": "regular",
        }
    )
    return plt


def _title(ax, text):
    ax.set_title(text, loc="left", fontweight="bold", color=INK, pad=6)


def figure_1(plt):
    """The three valleys for c = 13, 30, 50, and a long view for c = 13."""
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.2))
    panels = [(13, "connes", "zeta"), (30, "connes", "zeta"), (50, "connes", "zeta"), (13, "connes_N480", "zeta_N480")]
    for ax, (c, kc, kz) in zip(axes.ravel(), panels):
        L, EJ = math.log(c), 4.0 * math.pi * c
        C, Z = load_valley(f"c{c}_{kc}"), load_valley(f"c{c}_{kz}")
        long_view = kc.endswith("N480")
        V_top = 0.9 * C["meta"]["top_level"] if long_view else 0.9 * min(C["meta"]["top_level"], Z["meta"]["top_level"])
        V_top_z = 0.9 * Z["meta"]["top_level"]
        x_max = 1.04 * float(ring_halfwidth(V_top, L))
        # ring parabola (exact formula) and smooth closed form (refined model), drawn first so the data lie on top
        xs = np.linspace(0.0, x_max, 1500)
        ax.plot(xs, ring_parabola(xs, L), color=AQUA, lw=1.2, label="ring alone: parabola $\\pi/L + (\\pi x/L)^2$")
        Vf = np.linspace(smooth.V0_LITERATURE + 0.01, V_top, 3000)
        ax.plot(connes_halfwidth(Vf, c, True), Vf, color=INK, lw=0.9, ls=(0, (5, 3)), label="smooth Connes valley, closed form", zorder=4)
        for d, col, lab, lim in ((Z, ORANGE, "true zeros", V_top_z), (C, BLUE, "Connes object", V_top)):
            Vs_ref = smooth.V_of_x_fast(np.maximum(d["x"], 1e-9)) if col == ORANGE else None
            if col == ORANGE:
                keep = Vs_ref <= lim
            else:
                keep = blur(d["V"], 0.3, float(d["x"][1] - d["x"][0])) <= lim
                keep &= d["x"] <= x_max
            ax.plot(d["x"][keep][::4], d["V"][keep][::4], color=col, lw=0.7, label=f"valley of the {lab}", zorder=3 if col == BLUE else 2)
        ax.axhline(EJ, color=INK_2, lw=0.9, ls=(0, (6, 4)), zorder=1)
        ax.text(0.012 * x_max, EJ + 0.012 * V_top, f"$4\\pi c$ = {EJ:.0f}", color=INK_2, fontsize=8, va="bottom")
        ax.set_xlim(0, x_max)
        ax.set_ylim(0, V_top * 1.02)
        ax.set_xlabel("x (distance from the centre of the valley)")
        ax.set_ylabel("height V(x) = energy")
        if long_view:
            _title(ax, f"c = 13, matrix doubled (N = 480): {len(C['levels'])} levels, up to {V_top / EJ:.1f} x $4\\pi c$")
        else:
            _title(ax, f"c = {c}: {len(C['levels'])} levels in each list")
        # direct labels (in ink, next to the lines)
        xl = 0.985 * x_max
        if long_view:
            ax.text(float(connes_halfwidth(0.80 * V_top, c, True)[0]) - 0.03 * x_max, 0.80 * V_top, "Connes object\n(on top of the ring parabola)", ha="right", va="center", fontsize=8)
            Vs = np.linspace(40.0, V_top, 4000)
            Vz = float(np.interp(0.80 * x_max, smooth.x_of_V(Vs), Vs))
            ax.text(0.80 * x_max, Vz - 0.07 * V_top, "true zeros", ha="center", va="top", fontsize=8)
        else:
            ax.text(float(smooth.x_of_V(0.45 * EJ)) - 0.04 * x_max, 0.45 * EJ + 0.07 * V_top, "true zeros and\nConnes object", ha="right", va="bottom", fontsize=8)
            ax.text(float(ring_halfwidth(0.33 * EJ, L)) + 0.03 * x_max, 0.33 * EJ - 0.03 * V_top, "ring alone", ha="left", va="top", fontsize=8)
    axes[0, 0].legend(loc="upper left", bbox_to_anchor=(0.0, 0.92), handlelength=2.4)
    fig.suptitle("The valley of the Connes object, next to the valley of the true zeros and the valley of the plain ring", x=0.01, y=0.995, ha="left", fontsize=11.5, fontweight="bold")
    fig.text(0.01, 0.948, "Each valley is built from its list of levels with the dressing method of experiment 7. Below the height $4\\pi c$ the blue and the orange valley are the same curve up to fine ripples.", fontsize=8.5, color=INK_2)
    fig.tight_layout(rect=(0, 0, 1, 0.945))
    fig.savefig(OUT / "fig1_connes_valley.png")
    plt.close(fig)


def figure_2(plt):
    """The join: in the levels (a, b, c) and in the valley (d)."""
    lev = load_part("levels")
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0))
    # (a) swing time minus L, from the density of the levels in windows
    ax = axes[0, 0]
    for col, c in zip(RAMP7, CUTOFFS):
        e = lev["cutoffs"][str(c)]
        rows = np.array(e["windows"]["rows"])
        ok = rows[:, 0] < 0.97 * e["top_ring_mode_over_join"]
        ax.plot(rows[ok, 0], e["L"] * (rows[ok, 1] - 1.0), color=col, lw=1.0, label=f"c = {c}")
    xx = np.linspace(0.12, 1.0, 200)
    ax.plot(xx, np.log(2 * xx), color=INK, lw=0.9, ls=(0, (5, 3)), label="zeta: ln(2 E / $4\\pi c$)")
    xx = np.linspace(1.0, 3.6, 200)
    ax.plot(xx, (1 - math.log(2)) / xx**2, color=INK, lw=0.9, ls=(0, (1.5, 2)), label="(1 - ln 2) / (E / $4\\pi c$)$^2$")
    ax.axvline(1.0, color=INK_2, lw=0.8, ls=(0, (6, 4)))
    ax.set_xlim(0.1, 3.6)
    ax.set_ylim(-1.3, 1.0)
    ax.set_xlabel("energy E / $4\\pi c$")
    ax.set_ylabel("$2\\pi$ x (density of levels) - L")
    _title(ax, "(a) Density of the levels: all seven cut-offs on one curve")
    ax.legend(ncol=2, loc="lower right", handlelength=2.2)
    # (b) width of the zone below the join
    ax = axes[0, 1]
    for thr, col in (("1e-06", RAMP7[1]), ("0.001", RAMP7[3]), ("0.01", RAMP7[6])):
        cs = [c for c in CUTOFFS if thr in lev["cutoffs"][str(c)]["error_passes"]]
        w = [1.0 - lev["cutoffs"][str(c)]["error_passes"][thr]["height_over_join"] for c in cs]
        ax.plot(cs, w, color=col, lw=1.0, marker="o", ms=4, label=f"error of a zero passes {float(thr):g} of a gap")
    cc = np.array([5.0, 50.0])
    ax.plot(cc, 0.62 * cc ** (-2.0 / 3.0), color=INK, lw=0.9, ls=(0, (5, 3)), label="slope of $c^{-2/3}$ (curve of experiment 24)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks(list(CUTOFFS))
    ax.set_xticklabels([str(c) for c in CUTOFFS])
    ax.minorticks_off()
    ax.set_yticks([0.03, 0.05, 0.1, 0.2, 0.5])
    ax.set_yticklabels(["0.03", "0.05", "0.1", "0.2", "0.5"])
    ax.set_xlabel("cut-off c")
    ax.set_ylabel("1 - E / $4\\pi c$  (distance below the join)")
    _title(ax, "(b) How far below $4\\pi c$ the zeros start to go wrong")
    ax.legend(loc="lower left", handlelength=2.2)
    # (c) offset from the ring above the join
    ax = axes[1, 0]
    big = levels_N480()
    for col, c in zip(RAMP7, CUTOFFS):
        sp, EJ = TWO_PI / math.log(c), 4.0 * math.pi * c
        if c in big:
            z, N_used = big[c], 480
        else:
            z, N_used = stored_run(c)["levels"], stored_run(c)["N"]
        n = np.arange(1, len(z) + 1)
        sel = (z > EJ) & (z < 0.9 * N_used * sp)
        ax.plot(z[sel] / EJ, (z[sel] / sp - n[sel]) / missing_levels_at_join(c), color=col, lw=0.8, label=f"c = {c}")
    xx = np.linspace(1.0, 30.0, 400)
    ax.plot(xx, 1.0 / xx, color=INK, lw=0.9, ls=(0, (5, 3)), label="1 / (E / $4\\pi c$)")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(1.0, 26.0)
    ax.set_ylim(0.03, 1.4)
    ax.set_xticks([1, 2, 3, 5, 10, 20])
    ax.set_xticklabels(["1", "2", "3", "5", "10", "20"])
    ax.minorticks_off()
    ax.set_xlabel("energy E / $4\\pi c$  (c = 5 to 20: matrix size 480; c = 30 to 50: stored lists)")
    ax.set_ylabel("m / m$_J$   (level n sits at ring position n + m)")
    _title(ax, "(c) Above the join: the slow return to the ring")
    ax.legend(loc="lower left", handlelength=2.2, ncol=2)
    # (d) the join in the valley
    ax = axes[1, 1]
    for col, c in zip((RAMP7[1], RAMP7[3], RAMP7[6]), MAIN):
        EJ = 4.0 * math.pi * c
        d = np.load(PARTS / f"halfwidths_c{c}.npz")
        show = d["Vq"] / EJ <= 1.45
        ax.plot(d["Vq"][show] / EJ, (d["xC"] - d["xZ"])[show], color=col, lw=1.1, label=f"c = {c}: built valleys")
        Vf = np.linspace(0.6 * EJ, d["Vq"][show][-1], 2000)
        ax.plot(Vf / EJ, connes_halfwidth(Vf, c, True) - smooth.x_of_V(Vf), color=col, lw=0.9, ls=(0, (5, 3)))
        x_end = d["Vq"][show][-1] / EJ
        y_end = float((d["xC"] - d["xZ"])[show][-1])
        if c == 50:      # label under the end of the dashed line, clear of the other lines
            y_dash = float(connes_halfwidth(Vf[-1:], c, True)[0] - smooth.x_of_V(Vf[-1:])[0])
            ax.text(x_end + 0.006, y_dash - 0.05, f"c = {c}", fontsize=8, va="top")
        elif c == 30:
            ax.text(x_end + 0.012, y_end - 0.07, f"c = {c}", fontsize=8, va="center")
        else:
            ax.text(x_end + 0.012, y_end, f"c = {c}", fontsize=8, va="center")
    ax.plot([], [], color=INK_2, lw=0.9, ls=(0, (5, 3)), label="closed form (smooth), same colours")
    ax.axvline(1.0, color=INK_2, lw=0.8, ls=(0, (6, 4)))
    ax.set_xlim(0.6, 1.55)
    ax.set_xlabel("energy V / $4\\pi c$")
    ax.set_ylabel("half-width of Connes valley - half-width of zeta valley")
    _title(ax, "(d) In the valley: the two shapes part at $4\\pi c$")
    ax.legend(loc="lower left", handlelength=2.2)
    fig.suptitle("The join at the height $4\\pi c$", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUT / "fig2_join.png")
    plt.close(fig)


def figure_3(plt):
    """Fine structure (Q3) and the noisy systems (Q4)."""
    fig, axes = plt.subplots(2, 2, figsize=(11.0, 8.0))
    c = 13
    L, EJ = math.log(c), 4.0 * math.pi * c
    sp = TWO_PI / L
    # (a) the level shifts across the join
    ax = axes[0, 0]
    z = kept_levels(levels_N480()[c], 480, sp)
    n = np.arange(1, len(z) + 1)
    below = z <= EJ
    ax.plot(z[below] / EJ, zeta_count(z[below]) - (n[below] - 0.5), color=BLUE, lw=0.8, marker="o", ms=2.2)
    d = np.load(PARTS / f"line_spectrum_c{c}.npz")
    ax.plot(d["E"] / EJ, d["fast"], color=BLUE, lw=0.8, marker="o", ms=2.2)
    ax.axvline(1.0, color=INK_2, lw=0.8, ls=(0, (6, 4)))
    ax.text(0.02, 0.985, "below the join: zeta zeros\n(shift from the smooth zeta count)", transform=ax.transAxes, fontsize=8, ha="left", va="top", color=INK)
    ax.text(0.985, 0.985, "above the join\n(shift from the slow trend)", transform=ax.transAxes, fontsize=8, ha="right", va="top", color=INK)
    ax.set_ylim(-0.45, 0.62)
    ax.set_xscale("log")
    ax.set_xlim(0.08, 6.4)
    ax.set_xticks([0.1, 0.2, 0.5, 1, 2, 5])
    ax.set_xticklabels(["0.1", "0.2", "0.5", "1", "2", "5"])
    ax.minorticks_off()
    ax.set_xlabel("energy E / $4\\pi c$   (c = 13, matrix size 480)")
    ax.set_ylabel("shift of a level, in mean gaps")
    _title(ax, "(a) The ripple of the levels gets smaller at the join, it does not stop")
    # (b) its line spectrum above the join
    ax = axes[0, 1]
    inside = d["tau"] <= L - 0.03
    ax.plot(d["tau"][inside], d["P"][inside], color=BLUE, lw=0.8)
    ymax = float(d["P"][inside].max()) * 1.25
    for q in range(2, c):
        t0 = math.log(q)
        if q in PRIME_POWERS:
            ax.axvline(t0, color=INK_2, lw=0.6, ls=(0, (2, 3)), zorder=0)
            ax.text(t0, ymax * 0.985, str(q), ha="center", va="top", fontsize=8, color=INK, bbox=dict(facecolor="white", edgecolor="none", pad=0.6))
            ax.plot([L - t0], [ymax * 0.90], marker="v", ms=4, color=INK_2, ls="none")
    ax.plot([], [], marker="v", ms=4, color=INK_2, ls="none", label="mirror images L - ln q (levels are almost equally spaced)")
    ax.set_ylim(0, ymax)
    ax.set_xlim(0.05, L - 0.03)
    ax.set_xlabel("frequency $\\tau$ of the ripple   (dotted lines: ln q for the prime powers q below c = 13)")
    ax.set_ylabel("strength (median = 1)")
    _title(ax, "(b) Above the join the ripple is made of the prime powers below c")
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.87), handlelength=1.0, facecolor="white", framealpha=1.0, frameon=True, edgecolor="none")
    # (c) fine structure of the valleys along x
    ax = axes[1, 0]
    c2 = 50
    pr = np.load(PARTS / f"profile_c{c2}.npz")
    ax.plot(pr["x"], pr["Z"], color=ORANGE, lw=1.0, label="valley of the true zeros")
    ax.plot(pr["x"], pr["C"], color=BLUE, lw=1.0, label="valley of the Connes object")
    ax.axvline(float(pr["xJ"]), color=INK_2, lw=0.8, ls=(0, (6, 4)))
    ax.text(float(pr["xJ"]) - 0.3, 0.6, "turning point of\nthe energy $4\\pi c$", ha="right", va="bottom", fontsize=8, color=INK_2)
    out_side = pr["x"] > float(pr["xJ"]) + 0.8
    ax.text(float(pr["xJ"]) + 0.5, float(pr["Z"][out_side].max()) + 0.5, "true zeros", fontsize=8, va="bottom")
    ax.text(float(pr["xJ"]) + 2.0, float(pr["C"][out_side].min()) - 0.4, "Connes", fontsize=8, va="top")
    ax.set_ylim(0, None)
    ax.set_xlim(0, pr["x"][-1] + 1.5)
    ax.set_xlabel(f"x   (c = {c2})")
    ax.set_ylabel("size of the fine ripple of the valley (rms)")
    _title(ax, "(c) The ripple of the valley: the same inside, weaker outside")
    ax.legend(loc="lower left", handlelength=2.2)
    # (d) noisy systems
    ax = axes[1, 1]
    nz = load_part("noise")
    etas = [float(k) for k in nz["systems"]["weights_with_errors"]]
    rows = list(nz["systems"]["weights_with_errors"].values())
    mean = np.array([r_["p_mean"] for r_ in rows])
    lo = np.array([r_["p_min"] for r_ in rows])
    hi = np.array([r_["p_max"] for r_ in rows])
    ax.errorbar(etas, mean, yerr=[mean - lo, hi - mean], color=BLUE, lw=1.0, marker="o", ms=4, capsize=2.5, elinewidth=0.8, label="true primes, each weight wrong by a random\npart up to $\\eta$ (mean and range of 8 draws)")
    rp = nz["systems"]["random_primes"]
    for y, text, va, dy in ((nz["systems"]["exact"]["p"], "exact primes", "bottom", 0.015), (rp["p_mean"], f"random primes (mean of {rp['draws_used']} draws)", "bottom", 0.015), (nz["systems"]["no_primes"]["p"], "no primes at all", "top", -0.02)):
        ax.axhline(y, color=INK_2, lw=0.9, ls=(0, (6, 4)))
        ax.text(3e-40, y + dy, text, fontsize=8, color=INK_2, va=va)
    ax.set_xscale("log")
    ax.set_xlabel("size $\\eta$ of the random error in the prime weights   (c = 13, matrix size 80)")
    ax.set_ylabel("place of the valley:  0 = zeta valley,  1 = ring parabola")
    ax.set_ylim(-0.1, 1.12)
    _title(ax, "(d) A noisy environment moves the valley from zeta to the ring")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.07), handlelength=2.2)
    fig.suptitle("Fine structure of the Connes valley, and the valley of a noisy system", x=0.01, ha="left", fontsize=11.5, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(OUT / "fig3_fine_structure.png")
    plt.close(fig)


def part_figures():
    plt = _style()
    figure_1(plt)
    figure_2(plt)
    figure_3(plt)
    log("figures written: fig1_connes_valley.png, fig2_join.png, fig3_fine_structure.png")


# ----------------------------------------------------------------------------------------------
# part summary
# ----------------------------------------------------------------------------------------------
def part_summary():
    summary = {
        "experiment": "29: the valley of the Connes object",
        "written": time.strftime("%Y-%m-%d %H:%M:%S"),
        "script": "experiments/exp29_connes_valley.py",
        "inputs": {
            "connes_levels": "results/exp24/runs/c{5,8,13,20,30,40,50}_N*.json, key all_zeros_of_transform",
            "connes_levels_doubled_matrix": "results/exp29/levels_N480.json, made from the ground states in results/exp19/runs/c{5,8,13,20}_N480.json",
            "zeta_zeros": "data/zeros_float_100000.npy",
            "noisy_systems": "results/exp21/cramer_lines.json and new small solves with experiments/exp21_environment.py",
        },
        "conventions": {
            "valley": "-psi'' + V(x) psi = E psi, levels are the heights themselves (zv.smooth)",
            "building_method": "dressing method in differential-equation form, zv.dress_ode.dressing_valley_ode (experiment 7), grid step 2.5e-4; levels checked by shooting (zv.shoot) and for three valleys by the sinc matrix solver (zv.solver)",
            "kept_levels": "eigenvalues not above the highest ring mode of the matrix, 2 pi N / L",
            "blur": "Gaussian average over a width in x; half-widths are read from valleys blurred over 0.3",
            "m_J": "2 c (1 - ln 2) - 11/8",
        },
        "parts": {},
    }
    for name in ("levels", "smooth", "build", "compare", "wiggle", "noise"):
        f = PARTS / f"{name}.json"
        if f.exists():
            summary["parts"][name] = json.loads(f.read_text())
    if (OUT / "levels_N480.json").exists():
        d = json.loads((OUT / "levels_N480.json").read_text())
        summary["parts"]["ncheck"] = {"check_N240_against_exp24_max_difference": d["check_N240_against_exp24"], "max_certified_radius_N480": d["max_radius"], "seconds": d["seconds"]}
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    log(f"summary written: {OUT / 'summary.json'}")

if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    PARTS.mkdir(parents=True, exist_ok=True)
    VALLEYS.mkdir(parents=True, exist_ok=True)
    wanted = sys.argv[1:] or ["ncheck", "levels", "smooth", "build", "compare", "wiggle", "noise", "figures", "summary"]
    _LOG = open(OUT / "run.log", "a")
    log(f"\n##### exp29_connes_valley.py {' '.join(wanted)}   started {time.strftime('%Y-%m-%d %H:%M:%S')}")
    table = {"ncheck": part_ncheck, "levels": part_levels, "smooth": part_smooth, "build": part_build, "compare": part_compare, "wiggle": part_wiggle, "noise": part_noise, "figures": part_figures, "summary": part_summary}
    for name in wanted:
        t0 = time.time()
        if name.startswith("build="):  # for example build=5,8 : only these cut-offs (used to measure memory on a small case first)
            part_build(tuple(int(v) for v in name[6:].split(",")))
        else:
            table[name]()
        log(f"[part {name} done in {time.time() - t0:.0f} s]")
