"""Experiment 4: negative control for the CCM construction.

The same code path (zv.ccm_general) is run on
  zeta                      regression against experiment 3
  chi3, chi4, chi5          real primitive characters (Euler product): mod 3 and
                            mod 4 odd, mod 5 even
  dh                        Davenport-Heilbronn function (functional equation,
                            no Euler product, zeros off the critical line)
  zeta_*                    zeta with damaged arithmetic (a prime dropped, the
                            prime weights rescaled, a prime replaced by a
                            neighbouring composite)

Run from the project folder:

    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py            # everything (cached)
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --stage zeros
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --stage checks
    PYTHONPATH=src .venv/bin/python experiments/exp4_negative_control.py --fresh    # ignore caches
    ... --only REGEX     compute only the uncached runs whose key matches
    ... --workers K      at most K worker processes (never more than 8)

Caches: results/exp4/zeros/ (true zeros), results/exp4/runs/ (one JSON per run).
Outputs: results/exp4/summary.json, checks.json, tables.md, runs.csv,
online_errors.csv, smallest_positive.csv, dh_offline.csv, dh_coefficients.csv.
"""
from __future__ import annotations

import argparse
import bisect
import csv
import json
import math
import os
import platform
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction
from pathlib import Path

import flint
from flint import acb, arb

from zv import ccm
from zv import ccm_general as cg

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "exp4"
RUNS = OUT / "runs"
ZEROS = OUT / "zeros"
MAX_WORKERS = 8
MAX_PREC = 8192
N_ONLINE = 50            # true zeros on the line compared in every run ...
N_ONLINE_BY_TRUTH = {"dh": 110}   # ... except: Davenport-Heilbronn, up to height 185


def n_online(tname: str) -> int:
    return N_ONLINE_BY_TRUTH.get(tname, N_ONLINE)


def dist_columns(name: str):
    return (1, 5, 10, 20, 40, 60, 80, 110) if truth_name(name) == "dh" else (1, 5, 10, 20, 40)


FAILED = {}
SKIPPED = []

# height up to which all zeros are located (zero-side check), number of
# zeros on the line computed to high precision, and that precision (bits)
ZERO_SPECS = {
    "chi3": {"T": 800.0, "n_hp": 60, "hp_bits": 2048},
    "chi4": {"T": 800.0, "n_hp": 60, "hp_bits": 2048},
    "chi5": {"T": 800.0, "n_hp": 60, "hp_bits": 2048},
    "dh": {"T": 800.0, "n_hp": 110, "hp_bits": 2048},
}
WINDOW = 10.0
WINDOW_OFFSET = 0.3137


# ---------------------------------------------------------------------------
# specifications by name
# ---------------------------------------------------------------------------
def make_spec(name: str) -> cg.LSpec:
    if name == "zeta":
        return cg.zeta_spec()
    if name == "chi3":
        return cg.character_spec("chi3", [1, -1, 0], 1, 3)
    if name == "chi4":
        return cg.character_spec("chi4", [1, 0, -1, 0], 1, 4)
    if name == "chi5":
        return cg.character_spec("chi5", [1, -1, -1, 1, 0], 0, 5)
    if name == "dh":
        return cg.davenport_heilbronn_spec()
    m = re.fullmatch(r"zeta_drop(\d+)", name)
    if m:
        return cg.damaged_zeta_spec("drop", p=int(m.group(1)))
    m = re.fullmatch(r"zeta_scale(\d+)_(\d+)", name)
    if m:
        return cg.damaged_zeta_spec("scale", scale=Fraction(int(m.group(1)), int(m.group(2))))
    m = re.fullmatch(r"zeta_(\d+)to(\d+)", name)
    if m:
        return cg.damaged_zeta_spec("replace", p=int(m.group(1)), m=int(m.group(2)))
    raise ValueError("unknown spec " + name)


def truth_name(name: str) -> str:
    """Whose true zeros a run is compared with."""
    return "zeta" if name.startswith("zeta") else name


def effective_cutoff(name: str, cutoff: Fraction) -> float:
    q = {"chi3": 3, "chi4": 4, "chi5": 5, "dh": 5}.get(name, 1)
    return float(cutoff) / q


def start_prec(name: str, cutoff: Fraction, N: int) -> int:
    """First precision tried (doubled automatically when a certificate fails).
    Heuristic: the lowest eigenvalue has about 4.6 * cutoff / conductor
    digits (observed), and about 10 bits per digit are needed."""
    if name.startswith("zeta_"):
        return 256
    p = 256
    while p < 46 * effective_cutoff(name, cutoff) and p < MAX_PREC:
        p *= 2
    return p


# ---------------------------------------------------------------------------
# stage 1: true zeros of the functions with periodic coefficients
# ---------------------------------------------------------------------------
def zeros_window(name: str, t1: float, t2: float):
    """All zeros with t1 < Im <= t2: on the line by sign changes, the total
    by the argument principle, the rest by a Newton search off the line."""
    spec = make_spec(name)
    t0 = time.time()
    online = cg.online_zeros(spec, t1, t2, 0.02)
    count = cg.count_zeros(spec, t1, t2)
    total = int(round(count))
    offline = []
    note = ""
    if total != len(online):
        online_fine = cg.online_zeros(spec, t1, t2, 0.002)
        if len(online_fine) > len(online):
            note = "close pair found with the fine grid; "
            online = online_fine
    if total != len(online):
        for grid in (0.2, 0.1, 0.05):
            offline = cg.offline_zeros(spec, t1, t2, grid=grid)
            if len(online) + 2 * len(offline) == total:
                break
    complete = (len(online) + 2 * len(offline) == total)
    return {"t1": t1, "t2": t2, "online": online, "offline": offline,
            "count_argument_principle": count, "complete": bool(complete),
            "note": note, "seconds": round(time.time() - t0, 1)}


def hp_zero(name: str, t0: float, bits: int):
    spec = make_spec(name)
    z = cg.refine_online_zero(spec, t0, bits)
    with ccm.working_precision(bits + 40):
        digits = int(bits * 0.30103) - 2
        return {"mid": z.mid().str(digits, radius=False),
                "rad": z.rad().str(3, radius=False)}


def compute_zeros(name: str, fresh: bool):
    path = ZEROS / (name + ".json")
    if path.exists() and not fresh:
        return json.loads(path.read_text())
    cfg = ZERO_SPECS[name]
    edges = [-0.5, 0.5]
    t = WINDOW + WINDOW_OFFSET
    while t < cfg["T"] + 1e-9:
        edges.append(t)
        t += WINDOW
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        wins = list(ex.map(zeros_window, [name] * (len(edges) - 1), edges[:-1], edges[1:]))
        online = [z for w in wins for z in w["online"]]
        offline = [z for w in wins for z in w["offline"]]
        hp = list(ex.map(hp_zero, [name] * cfg["n_hp"], online[:cfg["n_hp"]],
                         [cfg["hp_bits"]] * cfg["n_hp"]))
    out = {"name": name, "T": edges[-1], "window_edges": edges,
           "n_online": len(online), "n_offline_pairs": len(offline),
           "all_windows_complete": all(w["complete"] for w in wins),
           "incomplete_windows": [(w["t1"], w["t2"]) for w in wins if not w["complete"]],
           "zeros_on_real_axis_window": wins[0]["count_argument_principle"],
           "online": online, "offline": offline,
           "hp_bits": cfg["hp_bits"], "online_hp": hp,
           "windows": [{k: w[k] for k in ("t1", "t2", "count_argument_principle",
                                           "complete", "note", "seconds")}
                       | {"n_online": len(w["online"]), "n_offline_pairs": len(w["offline"])}
                       for w in wins],
           "seconds": round(time.time() - t0, 1)}
    ZEROS.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(out, indent=1))
    return out


OFFLINE_HP_BITS = 1024
OFFLINE_HP_MAX_HEIGHT = 400.0


def offline_hp_zero(name: str, re_: float, im_: float, bits: int):
    spec = make_spec(name)
    rho, resid, step = cg.refine_offline_zero(spec, re_, im_, bits)
    with ccm.working_precision(bits + 40):
        digits = int(bits * 0.30103) - 2
        return {"re": rho.real.str(digits, radius=False),
                "im": rho.imag.str(digits, radius=False),
                "abs_L_at_zero_upper": resid, "last_newton_step_upper": step}


def compute_offline_hp(name: str, fresh: bool):
    """Off-line zeros below OFFLINE_HP_MAX_HEIGHT to OFFLINE_HP_BITS bits
    (Newton iteration, not certified)."""
    path = ZEROS / (name + "_offline_hp.json")
    if path.exists() and not fresh:
        return json.loads(path.read_text())
    t = json.loads((ZEROS / (name + ".json")).read_text())
    sel = [(a, b) for a, b in t["offline"] if b < OFFLINE_HP_MAX_HEIGHT]
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        hp = list(ex.map(offline_hp_zero, [name] * len(sel), [a for a, b in sel],
                         [b for a, b in sel], [OFFLINE_HP_BITS] * len(sel)))
    out = {"name": name, "bits": OFFLINE_HP_BITS, "certified": False, "zeros": hp}
    path.write_text(json.dumps(out, indent=1))
    return out


_TRUTH = {}
_OFFHP = {}


def true_offline(name: str, max_height: float):
    """Off-line zeros (Re > 1/2) below max_height as (re, im) arb pairs with a
    heuristic radius (not certified); high precision where available."""
    if name not in _OFFHP:
        path = ZEROS / (name + "_offline_hp.json")
        _OFFHP[name] = json.loads(path.read_text()) if path.exists() else {"zeros": [], "bits": 53}
    hp = _OFFHP[name]
    out = []
    rad = arb(2) ** (-(hp["bits"] - 20))
    for z in hp["zeros"]:
        if float(z["im"][:20]) < max_height:
            out.append((arb(z["re"]) + arb(0, rad), arb(z["im"]) + arb(0, rad)))
    t = load_truth(name)
    have = len(hp["zeros"])
    for re_, im_ in t["offline"][have:]:
        if im_ < max_height:
            out.append((arb(re_) + arb(0, 1e-9), arb(im_) + arb(0, 1e-9)))
    return out


def load_truth(name: str):
    if name not in _TRUTH:
        _TRUTH[name] = json.loads((ZEROS / (name + ".json")).read_text())
    return _TRUTH[name]


def true_online(name: str, count: int):
    """First `count` zeros on the line as arb balls (current precision)."""
    if name == "zeta":
        return [z.imag for z in acb.zeta_zeros(1, count)]
    t = load_truth(name)
    out = []
    for h in t["online_hp"][:count]:
        out.append(arb(h["mid"]) + arb(0, arb(h["rad"]) * 2))
    return out


# ---------------------------------------------------------------------------
# stage 2: checks
# ---------------------------------------------------------------------------
def check_regression():
    """General code with zeta data against zv.ccm (experiment 3)."""
    rows = []
    with ccm.working_precision(600):
        for c, N in ((13, 40), (30, 40), (Fraction(27, 2), 25)):
            T0 = ccm.weil_matrix(c, N)
            T1 = cg.general_matrix(cg.zeta_spec(), c, N)
            n = 2 * N + 1
            d = max(float(abs(T0[i, j] - T1[i, j]).abs_upper())
                    for i in range(n) for j in range(n))
            ov = all(T0[i, j].overlaps(T1[i, j]) for i in range(n) for j in range(n))
            rows.append({"cutoff": str(c), "N": N, "max_abs_difference_upper_bound": d,
                         "all_entries_overlap": bool(ov)})
    return {"description": "general_matrix(zeta) vs zv.ccm.weil_matrix, 600 bits",
            "rows": rows}


def check_fourier():
    import mpmath as mp
    rows = []
    for a, q in ((0, 1), (1, 3), (1, 4), (0, 5), (1, 5)):
        for width in (1, 2):
            lhs, rhs = cg.arch_fourier_check(a, q, width=width, dps=30)
            rows.append({"parity": a, "conductor": q, "gaussian_width": width,
                         "fourier_side": mp.nstr(lhs, 28), "x_space": mp.nstr(rhs, 28),
                         "abs_diff": float(abs(lhs - rhs))})
    return {"description": "x-space formula for W_R^{(q,a)} against the Fourier-side "
                           "definition (digamma), Gaussian test function, mpmath 30 digits",
            "max_abs_diff": max(r["abs_diff"] for r in rows), "rows": rows}


def check_arch_quadrature(dps=40):
    import mpmath as mp
    rows = []
    worst = 0.0
    pairs = [(0, 0), (1, 1), (7, 7), (40, 40), (0, 1), (3, -7), (10, 25), (-20, 20)]
    with ccm.working_precision(400):
        for name, cutoff in (("chi3", 13), ("chi4", 20), ("chi5", 13), ("dh", 13), ("dh", 40)):
            spec = make_spec(name)
            tab = cg.general_tables(spec, cutoff, 40)
            al, wd = tab["alpha"], tab["wr_diag"]
            for n, m in pairs:
                if n == m:
                    closed = wd[abs(n)]
                else:
                    an = al[n] if n >= 0 else -al[-n]
                    am = al[m] if m >= 0 else -al[-m]
                    closed = (am - an) / (n - m)
                quad = cg.arch_quad_general(spec, cutoff, n, m, dps)
                with mp.workdps(dps + 30):
                    cm = mp.mpf(closed.mid().str(dps + 30, radius=False))
                    diff = float(abs(cm - quad))
                worst = max(worst, diff)
                rows.append({"spec": name, "cutoff": cutoff, "n": n, "m": m,
                             "closed_form": closed.mid().str(25, radius=False),
                             "abs_diff": diff})
    return {"description": "W_R^{(q,a)}(V_n,V_m): closed form (digamma + series) vs "
                           "mpmath tanh-sinh quadrature of the x-space integral",
            "quadrature_dps": dps, "max_abs_diff": worst, "rows": rows}


def check_dh_function():
    """Davenport-Heilbronn function: kappa, functional equation, Dirichlet
    series, coefficients of -f'/f.  All in Arb at 256 bits."""
    out = {}
    with ccm.working_precision(256):
        spec = make_spec("dh")
        kap = cg.dh_kappa()
        out["kappa_closed_form"] = kap.str(40, radius=False)

        # kappa from the functional equation alone: f = A + kappa B with
        # A = 5^-s (zeta(s,1/5) - zeta(s,4/5)), B = 5^-s (zeta(s,2/5) - zeta(s,3/5));
        # Lambda(s) = Lambda(1-s) is linear in kappa.
        def parts(s):
            s = acb(s)
            g = (acb(5) / acb.pi()) ** (s / 2) * ((s + 1) / 2).gamma() * acb(5) ** (-s)
            A = g * (s.zeta(arb(1) / 5) - s.zeta(arb(4) / 5))
            B = g * (s.zeta(arb(2) / 5) - s.zeta(arb(3) / 5))
            return A, B
        sols = []
        for s0 in (acb(0.3, 7.7), acb(1.4, 31.25), acb(-0.6, 3.1)):
            A1, B1 = parts(s0)
            A2, B2 = parts(1 - s0)
            k = (A2 - A1) / (B1 - B2)
            sols.append({"s": str(complex(float(s0.real.mid()), float(s0.imag.mid()))),
                         "kappa_real": k.real.str(40, radius=False),
                         "kappa_imag_abs_upper": float(k.imag.abs_upper()),
                         "abs_diff_to_closed_form": float(abs(k - kap).abs_upper())})
        out["kappa_solved_from_functional_equation"] = sols

        # functional equation with the closed-form kappa
        fe = []
        for s0 in (acb(0.3, 7.7), acb(0.81, 85.7), acb(1.7, 140.2), acb(-0.9, 0.4),
                   acb(0.5, 300.0)):
            l1 = cg.completed_L(spec, s0)
            l2 = cg.completed_L(spec, 1 - s0)
            fe.append({"s": str(complex(float(s0.real.mid()), float(s0.imag.mid()))),
                       "relative_difference_upper_bound":
                           float((abs(l1 - l2) / abs(l1)).abs_upper())})
        out["functional_equation"] = fe
        out["functional_equation_statement"] = \
            "(5/pi)^(s/2) Gamma((s+1)/2) f(s) is invariant under s -> 1-s"

        # Dirichlet series with the periodic coefficients against Hurwitz zeta
        vals = spec.values()
        ds = []
        for s0, M in ((acb(20, 3), 3000), (acb(12, -5), 20000)):
            direct = acb(0)
            for n in range(1, M + 1):
                v = vals[(n - 1) % 5]
                if not (v == 0):
                    direct = direct + v * acb(n) ** (-s0)
            hz = cg.periodic_L(vals, s0)
            sig = float(s0.real.mid())
            ds.append({"s": str(complex(sig, float(s0.imag.mid()))), "terms": M,
                       "abs_diff": float(abs(direct - hz).abs_upper()),
                       "tail_bound": M ** (1 - sig) / (sig - 1)})
        out["dirichlet_series_vs_hurwitz"] = ds

        # coefficients of -f'/f
        nmax = 400
        c = cg.log_derivative_coeffs(lambda n: vals[(n - 1) % 5], nmax)
        out["coefficients_c"] = [{"n": n, "c": c[n].str(20, radius=False),
                                  "c_over_sqrt_n": float((c[n] / arb(n).sqrt()).mid())}
                                 for n in range(2, 61)]
        out["c6_minus_(1+kappa^2)log6"] = float(abs(c[6] - (1 + kap * kap) * arb(6).log()).abs_upper())
        out["max_abs_c_over_log_n_up_to_400"] = max(
            float((abs(c[n]) / arb(n).log()).mid()) for n in range(2, nmax + 1))
        out["argmax_abs_c_over_log_n"] = max(
            range(2, nmax + 1), key=lambda n: float((abs(c[n]) / arb(n).log()).mid()))
        # -f'/f(s) = sum c(n) n^-s at a point far to the right
        s0 = acb(9, 2)
        h = arb(2) ** (-80)
        f = lambda s: cg.periodic_L(vals, s)
        lhs = -(f(s0 + h) - f(s0 - h)) / (2 * h) / f(s0)
        rhs = acb(0)
        for n in range(2, nmax + 1):
            rhs = rhs + c[n] * acb(n) ** (-s0)
        out["log_derivative_series_check"] = {
            "s": "9+2j", "terms": nmax, "abs_diff": float(abs(lhs - rhs).abs_upper()),
            "expected_truncation": "about 400^-8 * |c| ~ 1e-20"}
        # prime-power support: character chi3 for contrast
        ch = make_spec("chi3")
        cc = cg.log_derivative_coeffs(lambda n: ch.values()[(n - 1) % 3], 30)
        out["contrast_chi3_c6_abs_upper"] = float(abs(cc[6]).abs_upper())
        # |f(s) - 1| <= zeta(sigma) - 1 (coefficients bounded by 1): no zeros
        # with Re s >= 1.73, hence (functional equation) none with Re s <= -0.73
        out["zeta_at_1.73_minus_1_upper"] = float((acb(arb("1.73")).zeta().real - 1).upper())
    return out


def check_zero_side(name: str, cutoffs=("13", "27/2", "40"), N=8):
    """tau[n,m] against the sum over all zeros (on and off the line) of
    Vhat_n(g) Vhat_m(g), Vhat_n(s) = 2 L^{-1/2} sin(sL/2)/(s - 2 pi n/L), plus
    the mean-density tail from height T:
       (4/L) (1/2pi) [log(q T/2pi) + 1 + c_L(cutoff)/sqrt(cutoff)] / T
    (the last term only when the cutoff is an integer: Landau's formula)."""
    spec = make_spec(name)
    if name == "zeta":
        with ccm.working_precision(80):
            gam = [complex(float(z.imag.mid())) for z in acb.zeta_zeros(1, 2000)]
        T = gam[-1].real
        n_off = 0
    else:
        t = load_truth(name)
        gam = [complex(g) for g in t["online"]]
        for re_, im_ in t["offline"]:
            gam.append(complex(im_, -(re_ - 0.5)))
            gam.append(complex(im_, +(re_ - 0.5)))
        T = t["T"]
        n_off = len(t["offline"])
    q = spec.conductor
    out = []
    worst = 0.0
    # sensitivity of the check to the off-line zeros: the same sum with those
    # zeros left out, and with them moved onto the critical line
    n_on = len(gam) - 2 * n_off
    variants = {}
    if n_off:
        variants = {"offline_zeros_omitted": gam[:n_on],
                    "offline_zeros_moved_onto_the_line":
                        gam[:n_on] + [complex(g.real, 0.0) for g in gam[n_on:]]}
    worst_variant = {k: 0.0 for k in variants}
    for cs in cutoffs:
        cutoff = Fraction(cs)
        with ccm.working_precision(200):
            tab = cg.general_tables(spec, cutoff, N)
            M = cg.general_matrix(spec, cutoff, N, tab)
            L = float(tab["L"].mid())
            lam_c = 0.0
            if cutoff.denominator == 1:
                for k, wt in tab["weights"]:
                    if k == cutoff:
                        lam_c = float(wt.mid())
            entries = {(n, m): float(M[n + N, m + N].mid())
                       for n, m in [(0, 0), (1, 1), (0, 1), (2, -3), (5, 5), (8, 8), (-4, 7)]}
        d = 2 * math.pi / L
        tail = (4 / L) * (math.log(q * T / (2 * math.pi)) + 1
                          + lam_c / math.sqrt(float(cutoff))) / (2 * math.pi * T)
        rows = []
        for (n, m), entry in entries.items():
            s = 0.0
            import cmath
            for g in gam:
                for gg in (g, -g):
                    sn = cmath.sin(gg * L / 2)
                    s += ((4 / L) * sn * sn / ((gg - d * n) * (gg - d * m))).real
            diff = entry - (s + tail)
            worst = max(worst, abs(diff))
            for vk, vg in variants.items():
                sv = 0.0
                for g in vg:
                    for gg in (g, -g):
                        sn = cmath.sin(gg * L / 2)
                        sv += ((4 / L) * sn * sn / ((gg - d * n) * (gg - d * m))).real
                worst_variant[vk] = max(worst_variant[vk], abs(entry - (sv + tail)))
            rows.append({"n": n, "m": m, "matrix_entry": entry, "sum_over_zeros": s,
                         "tail_estimate": tail, "difference": diff})
        out.append({"cutoff": cs, "c_L_of_cutoff": lam_c, "entries": rows})
    return {"spec": name, "zeros_up_to_height": T, "n_zeros_on_line": len(gam) - 2 * n_off,
            "n_offline_pairs": n_off, "max_abs_difference": worst,
            "max_abs_difference_with_wrong_zero_lists": worst_variant, "by_cutoff": out}


# ---------------------------------------------------------------------------
# stage 3: runs
# ---------------------------------------------------------------------------
def run_key(name: str, cutoff: Fraction, N: int) -> str:
    return "%s_c%s_N%d" % (name, str(cutoff).replace("/", "_"), N)


def _s(x: arb, digits: int = 12) -> str:
    return x.mid().str(digits, radius=False)


def _f(x) -> float:
    return float(arb(x).mid())


def do_run(name: str, cutoff_str: str, N: int, prec0: int):
    cutoff = Fraction(cutoff_str)
    spec = make_spec(name)
    tname = truth_name(name)
    t0 = time.time()
    prec = prec0
    attempts_all = []
    while True:
        res, attempts = cg.run_general_adaptive(spec, cutoff, N, prec, max_prec=MAX_PREC)
        attempts_all += [list(a) for a in attempts]
        prec = res["prec_bits"]
        with ccm.working_precision(prec):
            zs = res["zeros"]
            zre = [float(z.real.mid()) for z in zs]
            gam = true_online(tname, n_online(tname))
            online, need_more, floor_hit = nearest_distances(zs, gam)
        if not need_more or prec >= MAX_PREC or not res["zeros_info"]["certified"]:
            break
        attempts_all.append([prec, "distance radius too large"])
        prec *= 2

    with ccm.working_precision(prec):
        L = res["L"]
        Lf = float(L.mid())
        ev_e, ev_o = res["approx_even"], res["approx_odd"]
        # consecutive zeros on the line matched to better than 1e-3
        resolved = 0
        for o in online:
            if float(o["dist"]) < 1e-3:
                resolved += 1
            else:
                break
        out = {
            "key": run_key(name, cutoff, N), "spec": name, "cutoff": str(cutoff),
            "cutoff_float": float(cutoff), "N": N, "matrix_size": 2 * N + 1,
            "prec_bits": prec, "precision_attempts": attempts_all,
            "L": _s(L, 20), "basis_max_height": 2 * math.pi * N / Lf,
            "parity_a": spec.parity, "conductor": spec.conductor, "pole": spec.pole,
            "n_weights": len(res["weights"]),
            "weights": [[k, _s(wt, 15)] for k, wt in res["weights"][:60]],
            "series_terms": res["series_terms"], "series_tail_bound": res["series_tail_bound"],
            "ground_state_parity": res["parity"],
            "even_simple_certified": bool(res["even_simple"]),
            "lowest_eigenvalue": _s(res["eps"], 15),
            "lowest_eigenvalue_radius": res["eps"].rad().str(3, radius=False),
            "lowest_eigenvalue_sign": "+" if res["eps"] > 0 else ("-" if res["eps"] < 0 else "?"),
            "separation_level_sigma": _s(res["sigma"], 6),
            "approx_even_eigenvalues": [_s(x) for x in ev_e],
            "approx_odd_eigenvalues": [_s(x) for x in ev_o],
            "n_negative_even": res["n_negative_even"], "n_negative_odd": res["n_negative_odd"],
            "largest_eigenvalue": _s(res["max_even"] if res["max_even"] > res["max_odd"]
                                     else res["max_odd"], 8),
            "xi_certified": bool(res["xi_certified"]),
            "zeros_certified": bool(res["zeros_info"]["certified"]),
            "n_nonreal_zeros": res["zeros_info"]["n_nonreal"],
            "n_zeros": len(zs),
            "zeros": [[z.real.mid().str(20, radius=False),
                       z.imag.mid().str(6, radius=False) if not z.imag.is_zero() else "0"]
                      for z in zs[:150]],
            "online": online,
            "limited_by_true_zero_precision": bool(floor_hit),
            "resolved_online_zeros_1e-3": resolved,
            "resolved_height": float(online[resolved - 1]["true"]) if resolved else 0.0,
            "reverse": reverse_stats(zs, tname, Lf, N),
        }
        if "lowest_even" in res:
            out["lowest_even_eigenvalue"] = _s(res["lowest_even"], 15)
        # k-th zero against k-th true zero (meaningful when all zeros are on the line)
        kth = []
        for k, g in enumerate(gam, 1):
            if k <= len(zs):
                kth.append(_s(abs(zs[k - 1] - g)))
        out["kth_error"] = kth
        # zeros off the line (Davenport-Heilbronn)
        if tname != "zeta":
            t = load_truth(tname)
            off = []
            for re_, im_ in t["offline"]:
                if im_ > min(200.0, 2 * math.pi * N / Lf):
                    continue
                order = sorted(range(len(zs)), key=lambda j: abs(zre[j] - im_))[:3]
                near = sorted(zre[j] for j in order)
                off.append({"re": re_, "im": im_,
                            "distance_from_line": re_ - 0.5,
                            "nearest_approximants": near,
                            "min_height_difference": min(abs(x - im_) for x in near),
                            "min_complex_distance": min(math.hypot(x - im_, re_ - 0.5) for x in near)})
            out["offline"] = off
            # merged list of true heights (an off-line pair counts twice)
            heights = sorted([(g, "on") for g in t["online"]]
                             + [(im_, "off") for re_, im_ in t["offline"] for _ in (0, 1)])
            merged = []
            for k, (h, kind) in enumerate(heights[:120], 1):
                if k <= len(zs):
                    merged.append({"k": k, "true_height": h, "kind": kind,
                                   "approximant": zre[k - 1], "diff": zre[k - 1] - h})
            out["merged_heights"] = merged
    if res["n_negative_even"] + res["n_negative_odd"] > 0:
        out["smallest_positive_even"] = secondary(name, cutoff, N, prec)
    out["seconds"] = round(time.time() - t0, 1)
    return out


def nearest_distances(zs, gam):
    """For each true zero on the line (arb list): distance to the nearest of
    the zeros zs (acb list sorted by real part).  Returns (rows, need_more, floor_hit)."""
    zre = [float(z.real.mid()) for z in zs]
    rows = []
    need_more = floor_hit = False
    for k, g in enumerate(gam, 1):
        gf = float(g.mid())
        i = bisect.bisect_left(zre, gf)
        cand = [j for j in range(i - 3, i + 3) if 0 <= j < len(zs)]
        j = min(cand, key=lambda j: float(abs(zs[j] - g).mid()))
        dist = abs(zs[j] - g)
        rel = dist.rad() / abs(dist.mid()) if dist.mid() != 0 else arb(1)
        if not (rel < 1e-6):
            if g.rad() * 4 > dist.rad():
                floor_hit = True
            else:
                need_more = True
        rows.append({"k": k, "true": g.mid().str(25, radius=False),
                     "nearest": zs[j].real.mid().str(25, radius=False),
                     "nearest_imag": zs[j].imag.mid().str(8, radius=False)
                     if not zs[j].imag.is_zero() else "0",
                     "nearest_index": j + 1,
                     "dist": _s(dist), "dist_radius": dist.rad().str(3, radius=False),
                     "log10_dist": round(float((abs(dist.mid()).log() / arb(10).log()).mid()), 3)
                     if dist.mid() != 0 else None})
    return rows, need_more, floor_hit


_TRUE_FLOAT = {}


def reverse_stats(zs, tname: str, Lf: float, N: int):
    """The other direction (double precision is enough here): every zero of
    xihat with 0 <= Re z <= H against the nearest true zero.  H is the height
    of the last compared true zero on the line, at most 0.9 * 2 pi N / L."""
    if tname not in _TRUE_FLOAT:
        if tname == "zeta":
            with ccm.working_precision(64):
                on = [float(z.imag.mid()) for z in acb.zeta_zeros(1, 400)]
            off = []
        else:
            t = load_truth(tname)
            on, off = list(t["online"]), [tuple(x) for x in t["offline"]]
        _TRUE_FLOAT[tname] = (on, off)
    on, off = _TRUE_FLOAT[tname]
    H = min(on[n_online(tname) - 1] + 1e-6, 0.9 * 2 * math.pi * N / Lf)
    n_true = sum(1 for g in on if g <= H) + 2 * sum(1 for a, b in off if b <= H)
    cnt = 0
    unmatched = []
    for z in zs:
        zc = complex(float(z.real.mid()), float(z.imag.mid()))
        if zc.real > H:
            continue
        cnt += 1
        i = bisect.bisect_left(on, zc.real)
        d_on = min(abs(zc - on[j]) for j in range(max(0, i - 2), min(len(on), i + 2)))
        d_off = min((abs(zc - complex(b, sg * (a - 0.5))) for a, b in off for sg in (1, -1)),
                    default=float("inf"))
        if min(d_on, d_off) > 1e-3:
            unmatched.append([zc.real, zc.imag, d_on, d_off if d_off < 1e9 else None])
    return {"H": H, "n_true_zeros_below_H": n_true, "n_zeros_of_xihat_below_H": cnt,
            "n_not_within_1e-3_of_a_true_zero": len(unmatched),
            "first_unmatched_re_im_don_doff": unmatched[:12]}


def secondary(name: str, cutoff: Fraction, N: int, prec0: int):
    """When the form has negative eigenvalues: the eigenvector of the smallest
    positive even eigenvalue and the zeros of its Fourier transform."""
    spec = make_spec(name)
    tname = truth_name(name)
    prec = prec0
    max_prec = min(MAX_PREC, max(2048, 4 * prec0) if N < 400 else 2 * prec0)
    attempts = []
    while True:
        status = None
        try:
            with ccm.working_precision(prec):
                tab = cg.general_tables(spec, cutoff, N)
                sp = cg.smallest_positive_even(tab)
                if sp["certified"]:
                    try:
                        zs, zinfo = cg.certified_complex_zeros(sp["xi"], sp["L"])
                        zcert = True
                    except (ValueError, ZeroDivisionError):
                        zs, zinfo = None, None
                        zcert = False
                        status = "zeros not certified"
                else:
                    zs, zcert = None, False
                    status = "eigenvalue not certified (inertia counts %r)" % (sp["inertia_counts"],)
                if zs is None and prec >= max_prec:
                    zs, zinfo = cg.zeros_general(sp["xi"], sp["L"], certified_input=False)
                if zs is not None:
                    gam = true_online(tname, n_online(tname))
                    rows, need_more, floor_hit = nearest_distances(zs, gam)
                    if need_more and zcert and prec < max_prec:
                        status = "distance radius too large"
                    else:
                        Lf = float(sp["L"].mid())
                        out = {
                            "prec_bits": prec, "precision_attempts": attempts + [[prec, "ok"]],
                            "even_index": sp["index"],
                            "eigenvalue": _s(sp["mu"], 15),
                            "eigenvalue_radius": sp["mu"].rad().str(3, radius=False),
                            "certified_simple_and_isolated": bool(sp["certified"]),
                            "n_negative_even_certified": sp["n_negative_even"],
                            "n_negative_odd_certified": sp["n_negative_odd"],
                            "inertia_counts_0_lo_hi": sp["inertia_counts"],
                            "approx_even_eigenvalues": [_s(x) for x in sp["approx_even"]],
                            "zeros_certified": bool(zcert),
                            "n_nonreal_zeros": zinfo["n_nonreal"],
                            "nonreal_zeros": [[z.real.mid().str(25, radius=False),
                                               z.imag.mid().str(25, radius=False)]
                                              for z in zs if not z.imag.is_zero()
                                              and abs(float(z.imag.mid())) > 0][:40],
                            "online": rows,
                            "limited_by_true_zero_precision": bool(floor_hit),
                        }
                        res = 0
                        for o in rows:
                            if float(o["dist"]) < 1e-3:
                                res += 1
                            else:
                                break
                        out["resolved_online_zeros_1e-3"] = res
                        out["resolved_height"] = float(rows[res - 1]["true"]) if res else 0.0
                        out["reverse"] = reverse_stats(zs, tname, Lf, N)
                        if tname != "zeta":
                            off = []
                            for re_, im_ in true_offline(tname, min(400.0, 2 * math.pi * N / Lf)):
                                g = acb(im_, -(re_ - arb(1) / 2))
                                j = min(range(len(zs)), key=lambda j: float(abs(zs[j] - g).mid()))
                                dist = abs(zs[j] - g)
                                off.append({"re": re_.mid().str(20, radius=False),
                                            "im": im_.mid().str(20, radius=False),
                                            "nearest_real": zs[j].real.mid().str(20, radius=False),
                                            "nearest_imag": zs[j].imag.mid().str(20, radius=False)
                                            if not zs[j].imag.is_zero() else "0",
                                            "dist": _s(dist),
                                            "dist_radius": dist.rad().str(3, radius=False)})
                            out["offline"] = off
                        return out
        except (ValueError, ZeroDivisionError) as exc:
            status = "failed: " + str(exc)
        attempts.append([prec, status])
        if prec >= max_prec:
            return {"prec_bits": prec, "precision_attempts": attempts, "failed": True}
        prec *= 2


def run_all(jobs, fresh: bool, only: str = None):
    RUNS.mkdir(parents=True, exist_ok=True)
    results = {}
    todo = []
    for name, cutoff, N in jobs:
        key = run_key(name, cutoff, N)
        if key in results or key in [t[0] for t in todo]:
            continue
        path = RUNS / (key + ".json")
        if path.exists() and not fresh:
            results[key] = json.loads(path.read_text())
        elif only and not re.search(only, key):
            SKIPPED.append(key)
        else:
            todo.append((key, name, cutoff, N))
    todo.sort(key=lambda t: -(t[3] ** 3) * start_prec(t[1], t[2], t[3]) ** 1.5)
    if todo:
        print(f"  {len(todo)} runs to compute, {len(results)} cached", flush=True)
    with ProcessPoolExecutor(max_workers=MAX_WORKERS) as ex:
        futs = {ex.submit(do_run, name, str(c), N, start_prec(name, c, N)): key
                for key, name, c, N in todo}
        for fut in as_completed(futs):
            key = futs[fut]
            try:
                out = fut.result()
            except Exception as exc:
                FAILED[key] = repr(exc)
                print(f"  FAILED {key}: {exc!r}"[:300], flush=True)
                continue
            (RUNS / (key + ".json")).write_text(json.dumps(out, indent=1))
            results[key] = out
            print(f"  done {key:26s} prec={out['prec_bits']:5d} {out['ground_state_parity']:4s} "
                  f"eps={_e(out['lowest_eigenvalue']):>11s} d1={_e(out['online'][0]['dist']):>10s} "
                  f"res={out['resolved_online_zeros_1e-3']:3d} {out['seconds']:7.1f}s", flush=True)
    return results


# ---------------------------------------------------------------------------
# job lists
# ---------------------------------------------------------------------------
def job_lists():
    F = Fraction
    J = {}
    J["zeta"] = [("zeta", F(13), 120), ("zeta", F(13), 60), ("zeta", F(20), 120)]
    J["chi3"] = [("chi3", F(c), N) for c in (3, 5, 7, 10, 13, 17, 20, 23, 26, 29, 30, 37, 45, 60, 100)
                 for N in (120, 240)]
    J["chi3"] += [("chi3", F(c), N) for c in (13, 17, 23, 29, 37) for N in (50, 100)]  # Groskin
    J["chi4"] = [("chi4", F(c), N) for c in (7, 13, 20, 30, 45, 60, 100) for N in (120, 240)]
    J["chi5"] = [("chi5", F(c), N) for c in (7, 13, 20, 30, 34, 40, 50, 60, 80, 100, 150)
                 for N in (120, 240)] + [("chi5", F(c), 400) for c in (60, 100)]
    dh_c = [F(c) for c in (3, 5, 7, 10, 13, 16, 20, 24, 28, 30, 31, 32, 33, 34, 35, 36, 38,
                           40, 42, 44, 46, 48, 50, 55, 60, 70, 80, 100, 150, 200)] \
        + [F(63, 2), F(65, 2), F(67, 2)] \
        + [F(121, 4), F(61, 2), F(123, 4)]          # to locate the first sign change
    J["dh"] = [("dh", c, N) for c in sorted(dh_c) for N in (120, 240)] \
        + [("dh", F(c), 400) for c in (30, 32, 34, 40, 50, 60, 100)] \
        + [("dh", F(c), 60) for c in (13, 30, 34, 40, 60)]
    dam = []
    for c in (13, 20, 30):
        pmax = max(p for k, p in ccm.prime_powers(c) if p < c)
        names = ["zeta", "zeta_drop2", "zeta_drop%d" % pmax, "zeta_scale101_100",
                 "zeta_7to6", "zeta_11to10"]
        if c == 13:
            names += ["zeta_scale10001_10000", "zeta_scale1000001_1000000",
                      "zeta_scale10000000001_10000000000", "zeta_scale99_100",
                      "zeta_drop3", "zeta_drop5", "zeta_drop7"]
        for nm in names:
            for N in (120, 240):
                dam.append((nm, F(c), N))
    J["damaged"] = dam
    return J


# ---------------------------------------------------------------------------
# tables
# ---------------------------------------------------------------------------
# Groskin, arXiv:2605.20224 (unrefereed), table "L(s, chi_3): first-zero error
# across cutoffs" (matrix size 101, i.e. N = 50): cutoff, sign of his lowest
# eigenvalue at T = 400, first-zero error.
GROSKIN_CHI3 = [(13, "+", "4.18e-17"), (17, "+", "7.09e-25"), (23, "-", "2.00e-23"),
                (29, "-", "5.37e-18"), (37, "+", "7.30e-29")]


def _e(x, digits=4):
    if x is None:
        return "-"
    xs = str(x)
    neg = xs.startswith("-")
    if neg:
        xs = xs[1:]
    if "e" in xs:
        mant, ex = xs.split("e")
        out = "%.*fe%d" % (digits - 1, float(mant), int(ex))
    else:
        v = float(xs)
        if v == 0:
            return "0"
        ex = math.floor(math.log10(abs(v)))
        out = "%.*fe%d" % (digits - 1, v / 10 ** ex, ex)
    return ("-" if neg else "") + out


def cutoff_label(c: str) -> str:
    q = Fraction(c)
    return str(q.numerator) if q.denominator == 1 else str(float(q))


def sweep_rows(runs, name):
    rs = [r for r in runs.values() if r["spec"] == name]
    return sorted(rs, key=lambda r: (r["cutoff_float"], r["N"]))


def write_tables(path, summary):
    runs = summary["runs"]
    L = []
    w = L.append
    w("# Experiment 4: generated tables\n")
    w("Generated by experiments/exp4_negative_control.py on %s. Do not edit by hand.\n" % summary["date"])

    def sweep(title, names, note=""):
        w(title + "\n")
        if note:
            w(note + "\n")
        ks = dist_columns(names[-1])
        w("| input | cutoff | N | bits | ground state | lowest eigenvalue | lowest even | 2nd even | lowest odd | # neg. even + odd | zeros of xihat real | "
          + " | ".join("dist %d" % k for k in ks) + " | resolved | up to height | zeros of xihat below H: all / unmatched (true zeros below H) |")
        w("|" + "---|" * (14 + len(ks)))
        for name in names:
            for r in sweep_rows(runs, name):
                o = r["online"]
                gs = "even, simple" if r["even_simple_certified"] else r["ground_state_parity"]
                if r["zeros_certified"]:
                    zr = "yes (certified)"
                elif r["n_nonreal_zeros"]:
                    zr = "no: %d non-real (approx.)" % r["n_nonreal_zeros"]
                else:
                    zr = "yes (approx.)"
                rv = r["reverse"]
                w("| %s | %s | %d | %d | %s | %s | %s | %s | %s | %d + %d | %s | %s | %d | %.1f | %d / %d (%d) |" % (
                    name, cutoff_label(r["cutoff"]), r["N"], r["prec_bits"], gs,
                    _e(r["lowest_eigenvalue"]), _e(r["approx_even_eigenvalues"][0]),
                    _e(r["approx_even_eigenvalues"][1]), _e(r["approx_odd_eigenvalues"][0]),
                    r["n_negative_even"], r["n_negative_odd"], zr,
                    " | ".join(_e(o[k - 1]["dist"]) for k in ks),
                    r["resolved_online_zeros_1e-3"], r["resolved_height"],
                    rv["n_zeros_of_xihat_below_H"], rv["n_not_within_1e-3_of_a_true_zero"],
                    rv["n_true_zeros_below_H"]))
        w("")

    def sp_table(title, names, note=""):
        w(title + "\n")
        if note:
            w(note + "\n")
        if not names:
            w("(no runs)\n")
            return
        ks = dist_columns(names[-1])
        w("| input | cutoff | N | bits | neg. even, odd (certified) | smallest positive even eigenvalue | isolated simple (certified) | zeros certified | non-real zeros | "
          + " | ".join("dist %d" % k for k in ks)
          + " | resolved | up to height | zeros below H: all / unmatched (true zeros below H) | off-line zeros: distance to nearest zero |")
        w("|" + "---|" * (13 + len(ks)))
        for name in names:
            for r in sweep_rows(runs, name):
                sp = r.get("smallest_positive_even")
                if not sp:
                    continue
                if sp.get("failed"):
                    w("| %s | %s | %d | %d | failed: %s |" % (
                        name, cutoff_label(r["cutoff"]), r["N"], sp["prec_bits"],
                        "; ".join(str(a[1])[:60] for a in sp["precision_attempts"])))
                    continue
                o = sp["online"]
                off = "; ".join("%.1f: %s%s" % (float(x["im"]), _e(x["dist"], 3),
                                                 "" if x["nearest_imag"] != "0" else " (real)")
                                for x in sp.get("offline", [])[:6])
                rv = sp["reverse"]
                w("| %s | %s | %d | %d | %s, %s | %s | %s | %s | %d | %s | %d | %.1f | %d / %d (%d) | %s |" % (
                    name, cutoff_label(r["cutoff"]), r["N"], sp["prec_bits"],
                    sp["n_negative_even_certified"], sp["n_negative_odd_certified"],
                    _e(sp["eigenvalue"]), "yes" if sp["certified_simple_and_isolated"] else "no",
                    "yes" if sp["zeros_certified"] else "no", sp["n_nonreal_zeros"],
                    " | ".join(_e(o[k - 1]["dist"]) for k in ks),
                    sp["resolved_online_zeros_1e-3"], sp["resolved_height"],
                    rv["n_zeros_of_xihat_below_H"], rv["n_not_within_1e-3_of_a_true_zero"],
                    rv["n_true_zeros_below_H"], off or "-"))
        w("")

    note = ("Last column: number of zeros of xihat with 0 <= Re z <= H, how many of them are farther than "
            "1e-3 from every true zero (on or off the line), and in brackets the number of true zeros up to H "
            "(an off-line pair counts as two); H = height of the last compared true zero on the line, at most "
            "0.9 * 2 pi N / L. "
            "'dist k' = distance from the k-th true zero on the critical line to the nearest zero of xihat. "
            "'resolved' = number of consecutive true zeros on the line (from the lowest) matched to better "
            "than 1e-3, and the height of the last of them. '# neg.' = number of negative eigenvalues "
            "(approximate spectrum). The lowest eigenvalue is a certified enclosure; the ground state "
            "column is certified.")
    sweep("## A. Regression: zeta through the general code path", ["zeta"], note)
    sweep("## B. Positive controls: real primitive characters (Euler product)", ["chi3", "chi4", "chi5"])
    sweep("## C. Davenport-Heilbronn function (no Euler product, zeros off the line)", ["dh"])
    dam = sorted({r["spec"] for r in runs.values() if r["spec"].startswith("zeta_")})
    sweep("## D. Zeta with damaged arithmetic (distances are to the true zeta zeros)", ["zeta"] + dam)
    sp_note = ("Only for runs whose matrix has negative eigenvalues. The eigenvector is the one of the "
               "smallest positive eigenvalue of the even block; 'neg. even, odd' are the numbers of negative "
               "eigenvalues of the two blocks, certified by an LDL^T inertia count (None = not certified). "
               "'dist k' as in the other tables but for the Fourier transform of this eigenvector; its zeros "
               "may be non-real ('non-real zeros' counts them, both signs of the imaginary part). Last "
               "column: for each true zero off the line (given by its height), the distance in the complex "
               "plane from that zero to the nearest zero of the Fourier transform; '(real)' means the "
               "nearest one is a real zero.")
    sp_table("## C2. Davenport-Heilbronn: eigenvector of the smallest positive even eigenvalue", ["dh"], sp_note)
    sp_table("## D2. Damaged zeta: eigenvector of the smallest positive even eigenvalue", dam)

    w("## B2. Character mod 3 against Groskin (arXiv:2605.20224, unrefereed)\n")
    w("His values are computed with a truncated archimedean integral (T = 400); the sign is that of his "
      "lowest eigenvalue. His text speaks of a 101-eigenvalue spectrum with 50 odd eigenvalues (N = 50) "
      "but uses N = 100 elsewhere, so both are listed.\n")
    w("| cutoff | sign Groskin | first-zero error Groskin | N | lowest eigenvalue ours | ground state ours | first-zero error ours | ours/Groskin |")
    w("|---|---|---|---|---|---|---|---|")
    for c, sg, err in GROSKIN_CHI3:
        for N in (50, 100, 120, 240):
            r = runs.get(run_key("chi3", Fraction(c), N))
            if r:
                w("| %d | %s | %s | %d | %s | %s | %s | %.3g |" % (
                    c, sg, _e(err), N, _e(r["lowest_eigenvalue"]),
                    "even, simple" if r["even_simple_certified"] else r["ground_state_parity"],
                    _e(r["online"][0]["dist"]), float(r["online"][0]["dist"]) / float(err)))
    w("")

    # DH: off-line zeros
    w("## E. Davenport-Heilbronn: what the real zeros of xihat do at the zeros off the line\n")
    w("For each true zero off the line (height below min(200, 2 pi N/L)): the three zeros of xihat "
      "nearest in height. A pair rho, 1 - conj(rho) sits at each such height.\n")
    w("| cutoff | N | off-line zero | nearest zeros of xihat | min height diff. | min complex distance |")
    w("|---|---|---|---|---|---|")
    for r in sweep_rows(runs, "dh"):
        for o in r.get("offline", []):
            w("| %s | %d | %.6f + %.6f i | %s | %.3e | %.4f |" % (
                cutoff_label(r["cutoff"]), r["N"], o["re"], o["im"],
                ", ".join("%.6f" % x for x in o["nearest_approximants"]),
                o["min_height_difference"], o["min_complex_distance"]))
    w("")

    w("## F. Davenport-Heilbronn: k-th zero of xihat against the k-th true height\n")
    w("True heights sorted, an off-line pair counted twice. Largest |difference| over the true "
      "zeros on the line and over the off-line ones, among the first K heights below the given height.\n")
    w("| cutoff | N | heights below 80: max on-line diff | below 120: max on-line diff | below 120: off-line diffs |")
    w("|---|---|---|---|---|")
    for r in sweep_rows(runs, "dh"):
        m = r.get("merged_heights", [])
        on80 = [abs(x["diff"]) for x in m if x["kind"] == "on" and x["true_height"] < 80]
        on120 = [abs(x["diff"]) for x in m if x["kind"] == "on" and x["true_height"] < 120]
        off120 = [x["diff"] for x in m if x["kind"] == "off" and x["true_height"] < 120]
        w("| %s | %d | %s | %s | %s |" % (
            cutoff_label(r["cutoff"]), r["N"],
            "%.2e" % max(on80) if on80 else "-", "%.2e" % max(on120) if on120 else "-",
            ", ".join("%+.4f" % x for x in off120) if off120 else "-"))
    w("")

    ch = summary["checks"]
    w("## G. Checks\n")
    for r in ch["regression_zeta"]["rows"]:
        w("- regression zeta, cutoff %s, N = %d: all entries overlap = %s, max |difference| <= %.1e"
          % (r["cutoff"], r["N"], r["all_entries_overlap"], r["max_abs_difference_upper_bound"]))
    w("- x-space archimedean formula vs Fourier-side definition: max |diff| = %.1e (10 cases)"
      % ch["archimedean_fourier_side"]["max_abs_diff"])
    w("- archimedean closed forms vs quadrature: max |diff| = %.1e (%d entries)"
      % (ch["archimedean_closed_form_vs_quadrature"]["max_abs_diff"],
         len(ch["archimedean_closed_form_vs_quadrature"]["rows"])))
    for name, z in ch["zero_side"].items():
        w("- zero side, %s: %d zeros on the line and %d off-line pairs up to height %.1f; "
          "max |matrix entry - (sum over zeros + tail)| = %.1e"
          % (name, z["n_zeros_on_line"], z["n_offline_pairs"], z["zeros_up_to_height"],
             z["max_abs_difference"]))
    dhc = ch["davenport_heilbronn_function"]
    w("- Davenport-Heilbronn: kappa = %s; |kappa from the functional equation - closed form| <= %.1e; "
      "functional equation relative difference <= %.1e (5 points); Dirichlet series vs Hurwitz form "
      "<= %.1e; |c(6) - (1 + kappa^2) log 6| <= %.1e; series of -f'/f vs difference quotient %.1e; "
      "max |c(n)|/log n for n <= 400: %.3f at n = %d; zeta(1.73) - 1 <= %.4f"
      % (dhc["kappa_closed_form"],
         max(r["abs_diff_to_closed_form"] for r in dhc["kappa_solved_from_functional_equation"]),
         max(r["relative_difference_upper_bound"] for r in dhc["functional_equation"]),
         max(r["abs_diff"] for r in dhc["dirichlet_series_vs_hurwitz"]),
         dhc["c6_minus_(1+kappa^2)log6"], dhc["log_derivative_series_check"]["abs_diff"],
         dhc["max_abs_c_over_log_n_up_to_400"], dhc["argmax_abs_c_over_log_n"],
         dhc.get("zeta_at_1.73_minus_1_upper", float("nan"))))
    for vk, vv in ch["zero_side"]["dh"].get("max_abs_difference_with_wrong_zero_lists", {}).items():
        w("- zero side, dh, sensitivity: with %s the max |difference| becomes %.1e"
          % (vk.replace("_", " "), vv))
    w("")
    zt = summary["true_zeros"]
    w("## H. True zeros\n")
    w("| function | located up to height | on the line | off-line pairs | all windows consistent with the argument principle | zeros in |Im s| < 0.5 |")
    w("|---|---|---|---|---|---|")
    for name, z in zt.items():
        w("| %s | %.1f | %d | %d | %s | %d |" % (name, z["T"], z["n_online"], z["n_offline_pairs"],
                                             z["all_windows_complete"],
                                             int(round(abs(z["zeros_on_real_axis_window"])))))
    w("")
    if "dh" in zt:
        w("Davenport-Heilbronn zeros off the line found (Re s > 1/2; each has a mirror 1 - conj):\n")
        w("| Re s | Im s |")
        w("|---|---|")
        for re_, im_ in zt["dh"]["offline"]:
            w("| %.10f | %.10f |" % (re_, im_))
        w("")
    w("## J. Size of the small eigenvalue and resolved height against cutoff / conductor\n")
    w("Largest N available for each (input, cutoff). 'vector' = ground state, or, when the matrix has "
      "negative eigenvalues, the eigenvector of the smallest positive even eigenvalue (marked sp). "
      "'resolved height' = height of the last of the consecutive true zeros on the line (from the lowest) "
      "matched to better than 1e-3 ('>=' when all compared zeros are matched, so the value is only a lower "
      "bound). 2 pi e c/q is the height at which the number of zeros with |Im| <= T equals the dimension "
      "T L / pi of functions of duration L band-limited to [-T, T] (a heuristic, not a theorem). "
      "'basis' = 2 pi N / L, the largest frequency in the basis.\n")
    w("| input | cutoff | c/q | N | vector | eigenvalue | -log10(eigenvalue)/(c/q) | dist 1 | resolved zeros | resolved height | height/(c/q) | 2 pi e c/q | basis |")
    w("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for name in ["zeta", "chi3", "chi4", "chi5", "dh"]:
        best = {}
        for r in sweep_rows(runs, name):
            best[r["cutoff_float"]] = r
        for cf in sorted(best):
            r = best[cf]
            sp = r.get("smallest_positive_even")
            if sp and not sp.get("failed"):
                src, lab, ev = sp, "sp", sp["eigenvalue"]
            elif r["n_negative_even"] + r["n_negative_odd"] == 0:
                src, lab, ev = r, "ground", r["lowest_eigenvalue"]
            else:
                continue
            ceff = effective_cutoff(name, Fraction(r["cutoff"]))
            nres = src["resolved_online_zeros_1e-3"]
            full = nres == len(src["online"])
            w("| %s | %s | %.3g | %d | %s | %s | %.2f | %s | %d | %s%.1f | %.1f | %.0f | %.0f |" % (
                name, cutoff_label(r["cutoff"]), ceff, r["N"], lab, _e(ev),
                -math.log10(float(ev)) / ceff, _e(src["online"][0]["dist"]), nres,
                ">= " if full else "", src["resolved_height"], src["resolved_height"] / ceff,
                2 * math.pi * math.e * ceff, r["basis_max_height"]))
    w("")
    # ---- condensed tables -------------------------------------------------
    def gs_label(r):
        return "even, simple" if r["even_simple_certified"] else r["ground_state_parity"]

    def negs(r):
        sp = r.get("smallest_positive_even")
        if sp and not sp.get("failed") and sp["n_negative_even_certified"] is not None:
            return "%d + %d" % (sp["n_negative_even_certified"], sp["n_negative_odd_certified"])
        if r["n_negative_even"] + r["n_negative_odd"] == 0:
            return "0 + 0"
        return "%d + %d (approx.)" % (r["n_negative_even"], r["n_negative_odd"])

    w("## K. Condensed tables\n")
    w("Selected columns of the tables above. 'neg.' = number of negative eigenvalues of the even + odd "
      "block (certified, unless marked). 'd k' = distance from the k-th true zero on the line to the "
      "nearest zero of the Fourier transform of the vector named in the column group.\n")
    w("### K1. Zeta and the characters: ground state, N = 240\n")
    w("| input | cutoff | ground state | lowest eigenvalue | 2nd even | lowest odd | zeros real | d 1 | d 10 | d 40 | resolved zeros (height) |")
    w("|---|---|---|---|---|---|---|---|---|---|---|")
    for name in ["zeta", "chi3", "chi4", "chi5"]:
        for r in sweep_rows(runs, name):
            if r["N"] != 240:
                continue
            o = r["online"]
            nres = r["resolved_online_zeros_1e-3"]
            w("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s%d (%.0f) |" % (
                name, cutoff_label(r["cutoff"]), gs_label(r), _e(r["lowest_eigenvalue"]),
                _e(r["approx_even_eigenvalues"][1]), _e(r["approx_odd_eigenvalues"][0]),
                "certified" if r["zeros_certified"] else "no", _e(o[0]["dist"], 3), _e(o[9]["dist"], 3),
                _e(o[39]["dist"], 3), ">= " if nres == len(o) else "", nres, r["resolved_height"]))
    w("")
    w("### K2. Davenport-Heilbronn, N = 240\n")
    w("Left: the ground state (the CCM prescription). Right: the eigenvector of the smallest positive "
      "even eigenvalue ('sp'), computed only when there are negative eigenvalues. 'off-line' = distance "
      "in the complex plane from the true off-line zero at the given height to the nearest zero, "
      "'(r)' if that nearest zero is real.\n")
    w("| cutoff | ground state | lowest eigenvalue | lowest even | lowest odd | neg. | zeros real | d 1 | d 10 | d 40 | resolved (height) | sp eigenvalue | sp: non-real zeros | sp d 1 | sp d 10 | sp d 40 | sp d 80 | sp resolved (height) | sp off-line 85.7 | 114.2 | 166.5 | 176.7 | 240.4 |")
    w("|" + "---|" * 23)
    for r in sweep_rows(runs, "dh"):
        if r["N"] != 240:
            continue
        o = r["online"]
        row = "| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d (%.0f) |" % (
            cutoff_label(r["cutoff"]), gs_label(r), _e(r["lowest_eigenvalue"]),
            _e(r["approx_even_eigenvalues"][0]), _e(r["approx_odd_eigenvalues"][0]), negs(r),
            "certified" if r["zeros_certified"] else "not certified", _e(o[0]["dist"], 3),
            _e(o[9]["dist"], 3), _e(o[39]["dist"], 3), r["resolved_online_zeros_1e-3"], r["resolved_height"])
        sp = r.get("smallest_positive_even")
        if sp and not sp.get("failed"):
            q = sp["online"]
            offs = []
            for x in (sp.get("offline", []) + [None] * 5)[:5]:
                offs.append("-" if x is None else _e(x["dist"], 3) + (" (r)" if x["nearest_imag"] == "0" else ""))
            nres = sp["resolved_online_zeros_1e-3"]
            row += " %s | %d | %s | %s | %s | %s | %s%d (%.0f) | %s |" % (
                _e(sp["eigenvalue"]), sp["n_nonreal_zeros"], _e(q[0]["dist"], 3), _e(q[9]["dist"], 3),
                _e(q[39]["dist"], 3), _e(q[79]["dist"], 3), ">= " if nres == len(q) else "", nres,
                sp["resolved_height"], " | ".join(offs))
        else:
            row += " - |" * 12
        w(row)
    w("")
    w("### K3. Davenport-Heilbronn: sign of the lowest eigenvalue, parity of the ground state and number of negative even eigenvalues, by N\n")
    Ns = sorted({r["N"] for r in sweep_rows(runs, "dh")})
    w("| cutoff | " + " | ".join("N = %d" % n for n in Ns) + " |")
    w("|" + "---|" * (len(Ns) + 1))
    cuts = sorted({r["cutoff_float"] for r in sweep_rows(runs, "dh")})
    for cf in cuts:
        cells = []
        lab = None
        for n in Ns:
            rr = [r for r in sweep_rows(runs, "dh") if r["cutoff_float"] == cf and r["N"] == n]
            if not rr:
                cells.append("")
                continue
            r = rr[0]
            lab = cutoff_label(r["cutoff"])
            cells.append("%s, %s, %s" % (_e(r["lowest_eigenvalue"], 3),
                                         "even" if r["even_simple_certified"] else r["ground_state_parity"],
                                         negs(r)))
        w("| %s | %s |" % (lab, " | ".join(cells)))
    w("")
    w("### K4. Damaged zeta, N = 240\n")
    w("| input | cutoff | ground state | lowest eigenvalue | neg. | d 1 | d 5 | d 10 | resolved | sp eigenvalue | sp certified | sp: non-real zeros | sp d 1 | sp d 10 | sp resolved (height) |")
    w("|" + "---|" * 15)
    for name in ["zeta"] + dam:
        for r in sweep_rows(runs, name):
            if r["N"] != 240:
                continue
            o = r["online"]
            row = "| %s | %s | %s | %s | %s | %s | %s | %s | %d |" % (
                name, cutoff_label(r["cutoff"]), gs_label(r), _e(r["lowest_eigenvalue"]), negs(r),
                _e(o[0]["dist"], 3), _e(o[4]["dist"], 3), _e(o[9]["dist"], 3),
                r["resolved_online_zeros_1e-3"])
            sp = r.get("smallest_positive_even")
            if sp and not sp.get("failed"):
                q = sp["online"]
                nres = sp["resolved_online_zeros_1e-3"]
                row += " %s | %s | %d | %s | %s | %s%d (%.0f) |" % (
                    _e(sp["eigenvalue"]),
                    "yes" if sp["certified_simple_and_isolated"] and sp["zeros_certified"] else "no",
                    sp["n_nonreal_zeros"], _e(q[0]["dist"], 3), _e(q[9]["dist"], 3),
                    ">= " if nres == len(q) else "", nres, sp["resolved_height"])
            else:
                row += " - | - | - | - | - | - |"
            w(row)
    w("")
    w("## I. Run times\n")
    w("| run | bits | attempts | seconds |")
    w("|---|---|---|---|")
    for k in sorted(runs, key=lambda k: -runs[k]["seconds"])[:12]:
        r = runs[k]
        w("| %s | %d | %s | %.0f |" % (k, r["prec_bits"], "; ".join(
            "%d: %s" % (a, b[:30]) for a, b in r["precision_attempts"]), r["seconds"]))
    w("")
    w("Sum of run times over all %d runs: %.0f s of single-core time."
      % (len(runs), sum(r["seconds"] for r in runs.values())))
    Path(path).write_text("\n".join(L) + "\n")


def write_csvs(runs, truth):
    with open(OUT / "runs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["spec", "cutoff", "N", "prec_bits", "ground_state_parity",
                    "even_simple_certified", "lowest_eigenvalue", "lowest_even_approx",
                    "second_even_approx", "lowest_odd_approx", "n_negative_even", "n_negative_odd",
                    "zeros_certified_real", "n_nonreal_zeros",
                    "resolved_online_zeros", "resolved_height", "basis_max_height", "seconds"])
        for r in sorted(runs.values(), key=lambda r: (r["spec"], r["cutoff_float"], r["N"])):
            w.writerow([r["spec"], cutoff_label(r["cutoff"]), r["N"], r["prec_bits"],
                        r["ground_state_parity"], r["even_simple_certified"],
                        r["lowest_eigenvalue"], r["approx_even_eigenvalues"][0],
                        r["approx_even_eigenvalues"][1], r["approx_odd_eigenvalues"][0],
                        r["n_negative_even"], r["n_negative_odd"], r["zeros_certified"],
                        r["n_nonreal_zeros"], r["resolved_online_zeros_1e-3"],
                        "%.4f" % r["resolved_height"], "%.2f" % r["basis_max_height"], r["seconds"]])
    rs = sorted(runs.values(), key=lambda r: (r["spec"], r["cutoff_float"], r["N"]))
    with open(OUT / "online_errors.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["true_zero_index"] + ["%s c=%s N=%d" % (r["spec"], cutoff_label(r["cutoff"]), r["N"])
                                          for r in rs])
        for k in range(max(len(r["online"]) for r in rs)):
            w.writerow([k + 1] + [r["online"][k]["dist"] if k < len(r["online"]) else "" for r in rs])
    with open(OUT / "smallest_positive.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["spec", "cutoff", "N", "prec_bits", "n_negative_even_certified",
                    "n_negative_odd_certified", "smallest_positive_even_eigenvalue",
                    "certified_simple_and_isolated", "zeros_certified", "n_nonreal_zeros",
                    "resolved_online_zeros", "resolved_height"]
                   + ["dist_%d" % k for k in (1, 2, 3, 5, 10, 20, 30, 40, 50)]
                   + ["offline_%d_%s" % (i, f) for i in range(1, 5) for f in ("im", "dist", "nearest_is_real")])
        for r in rs:
            sp = r.get("smallest_positive_even")
            if not sp or sp.get("failed"):
                continue
            off = []
            for x in (sp.get("offline", []) + [None] * 4)[:4]:
                off += [x["im"], x["dist"], x["nearest_imag"] == "0"] if x else ["", "", ""]
            w.writerow([r["spec"], cutoff_label(r["cutoff"]), r["N"], sp["prec_bits"],
                        sp["n_negative_even_certified"], sp["n_negative_odd_certified"],
                        sp["eigenvalue"], sp["certified_simple_and_isolated"], sp["zeros_certified"],
                        sp["n_nonreal_zeros"], sp["resolved_online_zeros_1e-3"],
                        "%.4f" % sp["resolved_height"]]
                       + [sp["online"][k - 1]["dist"] for k in (1, 2, 3, 5, 10, 20, 30, 40, 50)] + off)
    with open(OUT / "dh_offline.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["cutoff", "N", "offline_re", "offline_im", "nearest_1", "nearest_2", "nearest_3",
                    "min_height_difference", "min_complex_distance"])
        for r in rs:
            if r["spec"] != "dh":
                continue
            for o in r.get("offline", []):
                near = o["nearest_approximants"] + [""] * (3 - len(o["nearest_approximants"]))
                w.writerow([cutoff_label(r["cutoff"]), r["N"], o["re"], o["im"]] + near[:3]
                           + [o["min_height_difference"], o["min_complex_distance"]])


def main():
    global MAX_WORKERS
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", default="all", choices=["all", "zeros", "checks", "runs"])
    ap.add_argument("--fresh", action="store_true")
    ap.add_argument("--only", default=None)
    ap.add_argument("--workers", type=int, default=MAX_WORKERS)
    args = ap.parse_args()
    MAX_WORKERS = max(1, min(8, args.workers))
    OUT.mkdir(parents=True, exist_ok=True)
    t_start = time.time()

    print("true zeros ...", flush=True)
    truth = {}
    for name in ZERO_SPECS:
        z = compute_zeros(name, args.fresh)
        truth[name] = z
        print("  %-5s T=%.1f on-line %d, off-line pairs %d, windows consistent: %s (%.0f s)"
              % (name, z["T"], z["n_online"], z["n_offline_pairs"], z["all_windows_complete"],
                 z["seconds"]), flush=True)
    offhp = compute_offline_hp("dh", args.fresh)
    print("  dh off-line zeros to %d bits: %d (max |f(rho)| <= %.1e)"
          % (offhp["bits"], len(offhp["zeros"]),
             max(z["abs_L_at_zero_upper"] for z in offhp["zeros"])), flush=True)
    if args.stage == "zeros":
        return

    print("checks ...", flush=True)
    t0 = time.time()
    cpath = OUT / "checks.json"
    if cpath.exists() and not args.fresh and args.stage != "checks":
        checks = json.loads(cpath.read_text())
        print("  (cached in results/exp4/checks.json; --stage checks recomputes)")
    else:
        checks = {
            "regression_zeta": check_regression(),
            "archimedean_fourier_side": check_fourier(),
            "archimedean_closed_form_vs_quadrature": check_arch_quadrature(),
            "davenport_heilbronn_function": check_dh_function(),
            "zero_side": {name: check_zero_side(name) for name in ("zeta", "chi3", "chi4", "chi5", "dh")},
        }
        checks["seconds"] = round(time.time() - t0, 1)
        cpath.write_text(json.dumps(checks, indent=1))
    print("  regression:", [(r["cutoff"], r["all_entries_overlap"], "%.1e" % r["max_abs_difference_upper_bound"])
                            for r in checks["regression_zeta"]["rows"]])
    print("  Fourier-side check max diff %.1e; quadrature max diff %.1e"
          % (checks["archimedean_fourier_side"]["max_abs_diff"],
             checks["archimedean_closed_form_vs_quadrature"]["max_abs_diff"]))
    for name, z in checks["zero_side"].items():
        print("  zero side %-5s max diff %.2e" % (name, z["max_abs_difference"]))
    dhc = checks["davenport_heilbronn_function"]
    print("  DH: kappa %s; FE max rel diff %.1e; c6 check %.1e" % (
        dhc["kappa_closed_form"][:20],
        max(r["relative_difference_upper_bound"] for r in dhc["functional_equation"]),
        dhc["c6_minus_(1+kappa^2)log6"]), flush=True)
    if args.stage == "checks":
        return

    print("runs ...", flush=True)
    lists = job_lists()
    jobs = [j for v in lists.values() for j in v]
    results = run_all(jobs, args.fresh, args.only)

    # regression of the whole pipeline against experiment 3
    reg = {}
    exp3 = ROOT / "results" / "exp3" / "runs" / "c13_N120_full.json"
    r4 = results.get(run_key("zeta", Fraction(13), 120))
    if exp3.exists() and r4:
        r3 = json.loads(exp3.read_text())
        reg = {"exp3_lowest_eigenvalue": r3["lowest_eigenvalue"],
               "exp4_lowest_eigenvalue": r4["lowest_eigenvalue"],
               "max_relative_difference_of_50_errors": max(
                   abs(float(a["abs_error"]) / float(b) - 1)
                   for a, b in zip(r3["zeros"], r4["kth_error"]))}

    with open(OUT / "dh_coefficients.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["n", "c(n)", "c(n)/sqrt(n)"])
        for row in checks["davenport_heilbronn_function"]["coefficients_c"]:
            w.writerow([row["n"], row["c"], row["c_over_sqrt_n"]])

    summary = {
        "experiment": "exp4: negative control for the CCM construction",
        "date": time.strftime("%Y-%m-%d %H:%M:%S"),
        "environment": {"python": sys.version.split()[0], "python_flint": flint.__version__,
                        "machine": platform.machine(), "max_workers": MAX_WORKERS,
                        "cpu_count": os.cpu_count()},
        "settings": {"online_zeros_compared": N_ONLINE, "online_zeros_compared_exceptions": N_ONLINE_BY_TRUTH,
                     "max_precision_bits": MAX_PREC,
                     "precision_rule": "start_prec(), doubled until the ground-state certificate "
                                       "succeeds and every distance has relative radius < 1e-6"},
        "checks": checks,
        "pipeline_regression_vs_exp3_c13_N120": reg,
        "true_zeros": {name: {k: v for k, v in z.items() if k not in ("online_hp",)}
                       for name, z in truth.items()},
        "failed_runs": FAILED, "skipped_runs": sorted(set(SKIPPED)),
        "run_groups": {g: [run_key(*j) for j in v] for g, v in lists.items()},
        "total_wall_seconds_this_invocation": round(time.time() - t_start, 1),
        "runs": {k: results[k] for k in sorted(results, key=lambda k: (
            results[k]["spec"], results[k]["cutoff_float"], results[k]["N"]))},
    }
    (OUT / "summary.json").write_text(json.dumps(summary, indent=1))
    write_tables(OUT / "tables.md", summary)
    write_csvs(results, truth)
    if reg:
        print("pipeline regression vs exp3 (cutoff 13, N=120): eps %s vs %s; max rel. diff of 50 errors %.1e"
              % (reg["exp4_lowest_eigenvalue"], reg["exp3_lowest_eigenvalue"],
                 reg["max_relative_difference_of_50_errors"]))
    if FAILED:
        print("FAILED RUNS:", FAILED)
    if SKIPPED:
        print("SKIPPED RUNS (--only):", sorted(set(SKIPPED)))
    print("wrote", OUT / "summary.json")
    print("wall time %.0f s" % (time.time() - t_start))


if __name__ == "__main__":
    main()
