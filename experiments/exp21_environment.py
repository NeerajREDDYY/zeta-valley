"""Experiment 21 (phase 2, dig 2): the Connes system in an uncertain environment.

The system: a wave on a segment of length ln c with a smooth background and one hop by ln k
for every prime power k < c (experiment 20). Here the hops are made uncertain.

  A. Disorder sweep. Every prime gets a random relative error of size eta, either in its hop
     strength or in its hop length. For each eta: where are the dark lines of the lowest even
     state? How many true zeros are left, how many false lines appear?  Test of a rule:
     number of false lines = (number of states of the exact system with energy below the
     energy shift caused by the error) - 1.
  B. Random primes (Cramer model: the integer n is "prime" with probability 1/ln n).
     Are there still zeros? How dense are the lines, and how do they repel each other
     (ratio statistic r: 0.39 = no repulsion, 0.60 = like zeta zeros / GUE, 1 = equal spacing)?
  C. Averaging. Many imperfect copies, each with its own random errors: add up the brightness
     of their spectra. Do the true zeros stay dark while the false lines wash out?

    PYTHONPATH=src .venv/bin/python experiments/exp21_environment.py

Time: about 15 minutes on 12 processes. Outputs go to results/exp21/.
"""

from __future__ import annotations

import json
import math
import random
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction

import flint
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from flint import acb_mat, arb, ctx

from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg

OUT = RESULTS / "exp21"
PREC = {13: 640, 20: 1024}
SIZE = {13: 80, 20: 150}
T_TOP = {13: 101.5, 20: 150.0}
SURFACE, TEXT, TEXT_2, GRID = "#ffffff", "#191919", "#666666", "#e6e6e6"
BLUE, ORANGE, AQUA, PURPLE = "#257de0", "#f47230", "#00b894", "#8e5bd0"


# ----------------------------------------------------------------------------- inputs
def noisy_spec(kind: str, eta: float, seed: int):
    """True primes with a random relative error (uniform in -eta..eta) per prime."""
    rng = random.Random(seed)
    cache = {}

    def weights(cutoff):
        out = []
        for k, p in ccm.prime_powers(cutoff):
            if p not in cache:
                cache[p] = arb(repr(eta)) * arb(Fraction(rng.randint(-10**9, 10**9), 10**9).numerator) / 10**9
            e = cache[p]
            if kind == "strength":
                out.append((k, arb(p).log() * (1 + e)))
            else:  # hop length: the prime p is moved to p (1 + e), its powers follow
                m = round(math.log(k) / math.log(p))
                out.append(((arb(p) * (1 + e)) ** m, arb(p).log()))
        return out

    return cg.LSpec("noisy_%s_%g_%d" % (kind, eta, seed), 0, 1, 1, weights)


def cramer_spec(seed: int, c: int):
    rng = random.Random(seed)
    chosen = [n for n in range(2, c) if n == 2 or rng.random() < 1 / math.log(n)]

    def weights(cutoff):
        out = []
        for q in chosen:
            k = q
            while k < cutoff:
                out.append((k, arb(q).log()))
                k *= q
        return out

    return cg.LSpec("cramer_%d" % seed, 0, 1, 1, weights), chosen


# ----------------------------------------------------------------------------- one system
def solve(spec, c: int, grid=None):
    """Lowest even state of the system: energies, dark lines, and (optionally) its spectrum."""
    N = SIZE[c]
    with ccm.working_precision(PREC[c]):
        tab = cg.general_tables(spec, Fraction(c), N)
        L = tab["L"]
        E, Om = ccm.parity_blocks(None, N, tab)
        vals, vec = cg._approx_spectrum(cg._mid_mat(E), vectors=True, index=0)
        ovals, _ = cg._approx_spectrum(cg._mid_mat(Om))
        x = [vec[i, 0] for i in range(N + 1)]
        r2 = arb(2).sqrt()
        xi = [x[0]] + [v / r2 for v in x[1:]]
        s = xi[0] + 2 * sum(xi[1:], arb(0))
        d = 2 * arb.pi() / L
        p = [(d * n) ** 2 for n in range(1, N + 1)]
        cc = [2 * xi[n] * p[n - 1] / s for n in range(1, N + 1)]
        M = acb_mat([[(p[i] if i == j else 0) - cc[i] for j in range(N)] for i in range(N)])
        roots = M.eig(algorithm="approx")
        lines = []
        nonreal = 0
        for w in roots:
            z = w.sqrt()
            re, im = float(z.real.mid()), float(z.imag.mid())
            if abs(im) < 1e-12 * max(1.0, abs(re)):
                lines.append(abs(re))
            else:
                nonreal += 1
        lines.sort()
        out = {
            "L": float(L.mid()),
            "even_energies_log10": [(float(abs(v).log().mid()) / math.log(10), 1 if v > 0 else -1) for v in vals[:40]],
            "lowest_even": float(vals[0].mid()) if abs(float(vals[0].mid())) > 1e-300 else 0.0,
            "lowest_even_log10": float(abs(vals[0]).log().mid()) / math.log(10),
            "lowest_even_sign": 1 if vals[0] > 0 else -1,
            "lowest_odd": float(ovals[0].mid()) if abs(float(ovals[0].mid())) > 1e-300 else 0.0,
            "odd_is_lower": bool(ovals[0] < vals[0]),
            "lines": lines, "not_real": nonreal,
        }
        if grid is not None:
            spec_vals = []
            f0 = None
            for t in [0.5] + list(grid):
                ta = arb(repr(float(t)))
                w = ta * ta
                tot = xi[0] / ta
                for n in range(1, N + 1):
                    tot = tot + 2 * xi[n] * ta / (w - p[n - 1])
                val = (ta * L / 2).sin() * tot
                if f0 is None:
                    f0 = val
                else:
                    r = val / f0
                    spec_vals.append(2 * float(abs(r).log().mid()) / math.log(10) if r != 0 else -400.0)
            out["log10_brightness"] = spec_vals
        return out


def true_zeros(n):
    with ccm.working_precision(256):
        return [float(z.imag.mid()) for z in flint.acb.zeta_zeros(1, n)]


def match(lines, gammas, top):
    g = [x for x in gammas if x < top]
    used = set()
    hit = 0
    for x in g:
        if lines:
            k = min(range(len(lines)), key=lambda i: abs(lines[i] - x))
            if abs(lines[k] - x) < 0.01:
                hit += 1
                used.add(k)
    below = [x for x in lines if x < top]
    return {"true_zeros_below_top": len(g), "found_within_0.01": hit, "lines_below_top": len(below),
            "false_lines": len(below) - hit}


def ratio_stat(levels):
    s = np.diff(np.asarray(levels))
    if len(s) < 3:
        return float("nan")
    r = np.minimum(s[1:], s[:-1]) / np.maximum(s[1:], s[:-1])
    return float(r.mean())


# ----------------------------------------------------------------------------- jobs
def job_sweep(args):
    c, kind, expo, seed = args
    eta = 10.0 ** (-expo)
    res = solve(noisy_spec(kind, eta, seed), c)
    res.update({"c": c, "kind": kind, "expo": expo, "eta": eta, "seed": seed})
    return res


def job_cramer(args):
    c, seed = args
    spec, chosen = cramer_spec(seed, c)
    res = solve(spec, c)
    res.update({"c": c, "seed": seed, "chosen": chosen})
    return res


def job_average(args):
    c, expo, seed, grid = args
    res = solve(noisy_spec("strength", 10.0 ** (-expo), seed), c, grid=grid)
    return {"c": c, "expo": expo, "seed": seed, "log10_brightness": res["log10_brightness"], "lines": res["lines"]}


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    gam = true_zeros(120)
    exact = {c: solve(cg.zeta_spec(), c, grid=list(np.arange(5.0, 60.0, 0.01)) if c == 13 else None) for c in (13, 20)}
    summary = {"exact": {str(c): {"even_energies_log10": exact[c]["even_energies_log10"],
                                   "match": match(exact[c]["lines"], gam, T_TOP[c])} for c in exact}}

    expos = [40, 35, 30, 25, 20, 16, 12, 10, 8, 6, 5, 4, 3, 2, 1.5, 1, 0.5, 0]
    sweep_jobs = [(13, kind, e, s) for kind in ("strength", "length") for e in expos for s in range(1, 9)]
    sweep_jobs += [(20, "strength", e, s) for e in (40, 30, 20, 12, 8, 6, 4, 3, 2, 1) for s in range(1, 4)]
    cramer_jobs = [(13, s) for s in range(1, 41)] + [(20, s) for s in range(1, 21)]
    grid = list(np.arange(5.0, 60.0, 0.01))
    avg_jobs = [(13, e, s, grid) for e in (2, 3) for s in range(1, 49)]
    with ProcessPoolExecutor(12) as pool:
        sweep = list(pool.map(job_sweep, sweep_jobs))
        cramer = list(pool.map(job_cramer, cramer_jobs))
        avg = list(pool.map(job_average, avg_jobs, chunksize=2))

    # ---- A: sweep table
    rows = []
    for c in (13, 20):
        ladder = [v for v, sgn in exact[c]["even_energies_log10"]]
        for kind in ("strength", "length"):
            for e in expos:
                runs = [r for r in sweep if r["c"] == c and r["kind"] == kind and r["expo"] == e]
                if not runs:
                    continue
                ms = [match(r["lines"], gam, T_TOP[c]) for r in runs]
                shift = float(np.median([r["lowest_even_log10"] for r in runs]))
                predicted = sum(1 for v in ladder if v < shift) - 1
                rows.append({
                    "c": c, "kind": kind, "eta": 10.0 ** (-e), "samples": len(runs),
                    "median_log10_energy_shift": shift,
                    "share_negative": float(np.mean([r["lowest_even_sign"] < 0 for r in runs])),
                    "true_zeros": ms[0]["true_zeros_below_top"],
                    "found_mean": float(np.mean([m["found_within_0.01"] for m in ms])),
                    "false_lines_mean": float(np.mean([m["false_lines"] for m in ms])),
                    "false_lines_min_max": [min(m["false_lines"] for m in ms), max(m["false_lines"] for m in ms)],
                    "lines_mean": float(np.mean([m["lines_below_top"] for m in ms])),
                    "predicted_false_lines": predicted,
                    "ring_count_below_top": T_TOP[c] * exact[c]["L"] / (2 * math.pi),
                    "not_real_mean": float(np.mean([r["not_real"] for r in runs])),
                })
    summary["A_sweep"] = rows
    print("A. disorder sweep (top height %.1f at c=13, %.1f at c=20)" % (T_TOP[13], T_TOP[20]))
    print("  c  kind      eta      energy shift  true found/of   false lines (min-max)  predicted   all lines  ring count")
    for r in rows:
        print(" %2d  %-8s %7.0e   10^%6.1f     %5.1f / %2d     %5.1f (%2d-%2d)          %3d        %5.1f     %5.1f" % (
            r["c"], r["kind"], r["eta"], r["median_log10_energy_shift"], r["found_mean"], r["true_zeros"],
            r["false_lines_mean"], r["false_lines_min_max"][0], r["false_lines_min_max"][1],
            r["predicted_false_lines"], r["lines_mean"], r["ring_count_below_top"]))

    # ---- B: random primes
    summary["B_cramer"] = {}
    for c in (13, 20):
        runs = [r for r in cramer if r["c"] == c]
        top = 1.5 * 2 * math.pi * c
        zr = ratio_stat([g for g in gam if g < top])
        ring = 2 * math.pi / exact[c]["L"]
        info = {
            "samples": len(runs), "top": top,
            "lowest_energy_min_median_max": [float(np.min([r["lowest_even"] for r in runs])),
                                             float(np.median([r["lowest_even"] for r in runs])),
                                             float(np.max([r["lowest_even"] for r in runs]))],
            "share_positive": float(np.mean([r["lowest_even_sign"] > 0 for r in runs])),
            "share_odd_lower": float(np.mean([r["odd_is_lower"] for r in runs])),
            "lines_below_top_mean": float(np.mean([sum(1 for x in r["lines"] if x < top) for r in runs])),
            "zeta_zeros_below_top": sum(1 for g in gam if g < top),
            "ring_levels_below_top": top / ring,
            "first_line_mean": float(np.mean([r["lines"][0] for r in runs])),
            "ratio_r_mean": float(np.nanmean([ratio_stat([x for x in r["lines"] if x < top]) for r in runs])),
            "ratio_r_zeta_same_range": zr,
            "spacing_std_over_ring_spacing": float(np.mean([np.std(np.diff([x for x in r["lines"] if x < top])) / ring for r in runs])),
            "zeros_within_0.05_mean": float(np.mean([sum(1 for g in gam if g < top and min(abs(x - g) for x in r["lines"]) < 0.05) for r in runs])),
            "not_real_mean": float(np.mean([r["not_real"] for r in runs])),
        }
        summary["B_cramer"][str(c)] = info
        print("B. random primes, c = %d (%d samples, lines below height %.0f):" % (c, len(runs), top))
        for k, v in info.items():
            print("     %-34s %s" % (k, v))

    # ---- C: averaging
    summary["C_average"] = {}
    g = np.array(grid)
    ex = np.array(exact[13]["log10_brightness"])
    curves = {}
    for e in (2, 3):
        arr = np.array([a["log10_brightness"] for a in avg if a["expo"] == e])
        mean_b = np.log10(np.mean(10.0 ** arr, axis=0))
        curves[e] = (arr[0], mean_b)
        # local minima of the averaged brightness and their depth against the smooth trend
        trend = np.poly1d(np.polyfit(g, mean_b, 3))(g)
        depth = mean_b - trend
        idx = [i for i in range(1, len(g) - 1) if depth[i] < depth[i - 1] and depth[i] < depth[i + 1] and depth[i] < -0.5]
        found = [(float(g[i]), float(depth[i])) for i in idx]
        zs = [x for x in gam if 5 < x < 60]
        hits = [x for x in zs if any(abs(x - t) < 0.05 for t, _ in found)]
        wrong = [t for t, _ in found if not any(abs(x - t) < 0.05 for x in zs)]
        single = arr[0] - np.poly1d(np.polyfit(g, arr[0], 3))(g)
        sidx = [i for i in range(1, len(g) - 1) if single[i] < single[i - 1] and single[i] < single[i + 1] and single[i] < -0.5]
        swrong = [float(g[i]) for i in sidx if not any(abs(x - g[i]) < 0.05 for x in zs)]
        shits = [x for x in zs if any(abs(x - g[i]) < 0.05 for i in sidx)]
        summary["C_average"]["eta_1e-%d" % e] = {
            "copies": int(arr.shape[0]), "true_zeros_in_range": len(zs),
            "average_dips": len(found), "average_dips_at_true_zeros": len(hits), "average_dips_elsewhere": wrong,
            "single_copy_dips": len(sidx), "single_copy_dips_at_true_zeros": len(shits), "single_copy_dips_elsewhere": len(swrong),
        }
        print("C. eta = 1e-%d, %d copies, heights 5 to 60 (%d true zeros): average spectrum has %d dips, %d at true zeros, "
              "%d elsewhere; one copy alone: %d dips, %d at true zeros, %d elsewhere" % (
                  e, arr.shape[0], len(zs), len(found), len(hits), len(wrong), len(sidx), len(shits), len(swrong)))

    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    (OUT / "cramer_lines.json").write_text(json.dumps([{"c": r["c"], "seed": r["seed"], "chosen": r["chosen"],
                                                         "lowest_even": r["lowest_even"], "lines": r["lines"][:80]} for r in cramer]))

    # ---- figure
    plt.rcParams.update({
        "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
        "font.family": "sans-serif", "font.size": 11, "text.color": TEXT, "axes.labelcolor": TEXT_2,
        "axes.edgecolor": GRID, "xtick.color": TEXT_2, "ytick.color": TEXT_2, "xtick.major.size": 0,
        "ytick.major.size": 0, "axes.spines.top": False, "axes.spines.right": False,
    })
    fig, ax = plt.subplots(1, 3, figsize=(17, 5))
    rs = [r for r in rows if r["c"] == 13 and r["kind"] == "strength"]
    x = [math.log10(r["eta"]) for r in rs]
    ax[0].plot(x, [r["found_mean"] for r in rs], color=BLUE, lw=2, marker="o", ms=4, label="true zeros still there (of %d)" % rs[0]["true_zeros"])
    ax[0].plot(x, [r["false_lines_mean"] for r in rs], color=ORANGE, lw=2, marker="o", ms=4, label="false lines")
    ax[0].plot(x, [r["predicted_false_lines"] for r in rs], color=TEXT, lw=1, ls="--", label="rule: states below the error, minus 1")
    ax[0].set_xlabel("size of the random error (power of ten)")
    ax[0].set_ylabel("number of dark lines below height %.0f" % T_TOP[13])
    ax[0].set_title("Disorder melts the zeros (cut-off 13)", loc="left", fontsize=12)
    ax[0].legend(frameon=False, fontsize=9)
    ax[0].grid(True, color=GRID, lw=0.6)

    top = 62.0
    ring = 2 * math.pi / exact[13]["L"]
    rowsets = [("true primes", [v for v in gam if v < top], ORANGE)]
    for r in [r for r in cramer if r["c"] == 13][:6]:
        rowsets.append(("random primes %d" % r["seed"], [v for v in r["lines"] if v < top], BLUE))
    rowsets.append(("no primes at all (ring)", list(np.arange(1, int(top / ring) + 1) * ring), TEXT_2))
    for i, (name, vals, col) in enumerate(rowsets):
        ax[1].vlines(vals, -i - 0.33, -i + 0.33, color=col, lw=1.6)
    ax[1].set_yticks([-i for i in range(len(rowsets))], [r[0] for r in rowsets])
    ax[1].set_xlim(0, top)
    ax[1].set_xlabel("height t")
    ax[1].set_title("Dark lines with true and with random primes", loc="left", fontsize=12)

    one, mean_b = curves[2]
    ax[2].plot(g, one, color=GRID, lw=1.0, label="one imperfect copy (error 1 in 100)")
    ax[2].plot(g, mean_b, color=BLUE, lw=1.6, label="48 imperfect copies added up")
    ax[2].plot(g, ex, color=ORANGE, lw=1.0, alpha=0.8, label="exact system")
    for v in gam:
        if 5 < v < 60:
            ax[2].axvline(v, color=TEXT_2, lw=0.4, ls=":")
    ax[2].set_ylim(-40, 2)
    ax[2].set_xlabel("height t (dotted: true zeros)")
    ax[2].set_ylabel("brightness (powers of ten)")
    ax[2].set_title("Averaging over the uncertain environment", loc="left", fontsize=12)
    ax[2].legend(frameon=False, fontsize=9, loc="upper right")
    fig.tight_layout()
    fig.savefig(OUT / "fig1_environment.png", dpi=150)


if __name__ == "__main__":
    main()
