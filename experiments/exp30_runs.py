"""Experiment 30, part 1: is the curve a property of the window or of the primes?

The law of experiment 24 (for zeta): the transform F of the lowest state of the Weil matrix obeys

    F(t) / F(0) = [Xi(t) / Xi(0)] * exp(c g(x) + f1(x) + O(1/c)),      x = t / (4 pi c).

Here the same thing is measured for inputs that are NOT zeta:

  group C   controls through this same code: zeta, the real characters mod 4 (odd) and mod 5 (even)
  group T1  the Davenport-Heilbronn function (functional equation, no Euler product, zeros off the line)
  group T2  the family from true to fake at modulus 7 (zv.ccm_family.family_spec(7, 1, t)), two cut-offs
  group T3  zeta with damaged prime weights (relative error eta), cut-off 13
  group T4  no arithmetic: no primes and no pole; no primes; no pole; random (Cramer) primes
  group K   checks: matrix size, working precision (one case repeated at twice the bits)

One run = one matrix. For each run this script stores, for one or two eigenvectors of the EVEN block
("lowest" = lowest even eigenvalue; "closest" = even eigenvalue closest to zero):

  - the eigenvalue (Rayleigh quotient mu, rigorous residual r) and the gap to the next even eigenvalue,
  - the ring values: ln |xi_j / xi_0| and the sign of (-1)^j xi_j / xi_0   (F(t_j) = sqrt(L) (-1)^j xi_j
    at the ring points t_j = 2 pi j / L),
  - all zeros of S(z) = sum_j xi_j / (z - t_j) (approximate eigenvalues polished by Newton; not certified),
  - reference functions at the ring points: ln |Lambda(1/2 + i t_j)| and its sign for the run's own
    completed function ("own"), for Riemann's Xi ("xi"), and for the Gamma factor alone ("gamma0").

Nothing is certified here except the residual of each eigenpair; the vectors are high-precision numerical
vectors (working precision at least 3.5 log2(1/eps) + 300 bits, as in experiment 26).

Machine safety: at most 4 worker processes (rule of 24 December 2026, evening), every job small
(N <= 240: measured about 0.25 GB per process at 1600 bits).

    PYTHONPATH=src ./.venv/bin/python experiments/exp30_runs.py GROUP [GROUP ...] [workers=2]
    (GROUP = C, T1, T2, T3, T4, K, or a run id; "list" prints the run ids)

Outputs go to results/exp30/runs/. Part 2 is exp30_analysis.py.
"""
from __future__ import annotations

import json
import math
import random
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from fractions import Fraction

from flint import acb, acb_mat, arb, arb_mat, ctx

from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg
from zv.ccm_family import family_spec, real_character_values

OUT = RESULTS / "exp30" / "runs"
WORKERS = 2
NMAX = 240          # larger matrices are refused (memory)


# ------------------------------------------------------------------------------------------------
# inputs
# ------------------------------------------------------------------------------------------------
def noisy_spec(eta: str, seed: int):
    """True primes; the weight of every prime (all its powers) is multiplied by (1 + e_p), e_p uniform in
    (-eta, eta). Same recipe as experiment 21 (kind "strength")."""
    rng = random.Random(seed)
    cache = {}

    def weights(cutoff):
        out = []
        for k, p in ccm.prime_powers(cutoff):
            if p not in cache:
                cache[p] = Fraction(rng.randint(-10 ** 9, 10 ** 9), 10 ** 9)
            f = Fraction(eta) * cache[p]
            out.append((k, arb(p).log() * (1 + arb(f.numerator) / f.denominator)))
        return out

    return cg.LSpec("noisy_%s_%d" % (eta, seed), 0, 1, 1, weights)


def cramer_spec(seed: int, c: int):
    """Random 'primes': 2, and every n in 3..c-1 with probability 1/ln n (as in experiment 21)."""
    rng = random.Random(seed)
    chosen = [n for n in range(2, c) if n == 2 or rng.random() < 1 / math.log(n)]

    def weights(cutoff):
        out = []
        for q in chosen:
            k = q
            while k < cutoff:
                out.append((k, arb(q).log()))
                k *= q
        return sorted(out, key=lambda t: t[0])

    return cg.LSpec("cramer_%d" % seed, 0, 1, 1, weights), chosen


def build_spec(case):
    kind = case["kind"]
    if kind == "zeta":
        return cg.zeta_spec()
    if kind == "chi4":
        return cg.character_spec("chi4", [1, 0, -1, 0], 1, 4)
    if kind == "chi5":
        return cg.character_spec("chi5", real_character_values(5), 0, 5)
    if kind == "chi3":
        return cg.character_spec("chi3", real_character_values(3), 1, 3)
    if kind == "dh":
        return cg.davenport_heilbronn_spec()
    if kind == "fam7":
        return family_spec(7, 1, case["t"])
    if kind == "scale":            # every prime weight times (1 + eta); eta is a decimal string, may be negative
        return cg.damaged_zeta_spec("scale", scale=1 + Fraction(case["eta"]))
    if kind == "noisy":
        return noisy_spec(case["eta"], case["seed"])
    if kind == "arch_only":        # no primes, no pole
        return cg.LSpec("arch_only", 0, 1, 0, lambda cutoff: [])
    if kind == "no_primes":        # pole, no primes
        return cg.LSpec("no_primes", 0, 1, 1, lambda cutoff: [])
    if kind == "no_pole":          # true primes, no pole
        return cg.LSpec("no_pole", 0, 1, 0, cg._zeta_weights)
    if kind == "cramer":
        return cramer_spec(case["seed"], int(Fraction(case["cutoff"])))[0]
    raise ValueError(kind)


def prec_rule(d: float, factor: float = 1.0) -> int:
    """Working precision in bits: 3.5 log2(e^{4 pi d}) + 300, rounded up to a multiple of 64."""
    bits = 3.5 * 4 * math.pi * d / math.log(2) + 300
    return 64 * math.ceil(bits * factor / 64)


def case(group, name, kind, cutoff, N, q=1, states=("lowest",), refs=("own",), pfac=1.0, **extra):
    c = Fraction(cutoff)
    d = float(c) / q
    cid = "%s_%s_c%s_N%d" % (group, name, str(cutoff).replace("/", "_"), N)
    if pfac != 1.0:
        cid += "_p%g" % pfac
    out = {"id": cid, "group": group, "name": name, "kind": kind, "cutoff": str(cutoff), "N": N,
           "conductor": q, "d": d, "prec": prec_rule(d, pfac), "states": list(states), "refs": list(refs)}
    out.update(extra)
    return out


def all_cases():
    cs = []
    # ---- C: controls (the law for true L-functions, through this code)
    for c in (5, 8, 13, 20):
        cs.append(case("C", "zeta", "zeta", c, 240))
    for d in (2, 3, 4, 5, 6, 8, 12):
        cs.append(case("C", "chi4", "chi4", 4 * d, 240, q=4))
    for d in (2, 4, 6, 8):
        cs.append(case("C", "chi5", "chi5", 5 * d, 240, q=5))
    for d in (4, 6):
        cs.append(case("C", "chi3", "chi3", 3 * d, 240, q=3))
    # ---- T1: Davenport-Heilbronn. Positive up to about 30.57; negative after
    for c in ("10", "15", "20", "25", "30", "61/2"):
        cs.append(case("T1", "dh", "dh", c, 240, q=5))
    for c in ("123/4", "32", "34", "36", "40", "50", "60", "80"):
        cs.append(case("T1", "dh", "dh", c, 240, q=5, states=("lowest", "closest")))
    # added after the first look: more cut-offs around the sign change
    for c in ("26", "28", "29"):
        cs.append(case("T1", "dh", "dh", c, 240, q=5))
    for c in ("31", "33", "35", "38"):
        cs.append(case("T1", "dh", "dh", c, 240, q=5, states=("lowest", "closest")))
    # added after the second look: the true character mod 4 at the same d as the Davenport-Heilbronn runs
    # (d = 5.2, 5.4, 5.6, 5.8, 7, 7.2, 7.6, 10, 16), and one more Davenport-Heilbronn cut-off
    for c in ("104/5", "108/5", "112/5", "116/5", "28", "144/5", "152/5", "40", "64"):
        cs.append(case("C", "chi4", "chi4", c, 240, q=4))
    cs.append(case("T1", "dh", "dh", "27", 240, q=5))
    # ---- T2: family at modulus 7, two fixed cut-offs (d = 5 and d = 8)
    for c in (35, 56):
        for t in ("0", "1/100", "1/10", "1/4", "1/2", "1", "2", "inf", "-1/100", "-1/20"):
            cs.append(case("T2", "fam7_t" + t.replace("/", "_"), "fam7", c, 240, q=7, t=t,
                           states=("lowest", "closest")))
    # ---- T3: zeta with damaged prime weights, c = 13
    etas = ["1e-70", "1e-62", "1e-60", "1e-59", "1e-58", "1e-57", "1e-56", "1e-54", "1e-50", "1e-45", "1e-40",
            "1e-35", "1e-30", "1e-25", "1e-20", "1e-16", "1e-12", "1e-10", "1e-8", "1e-6", "1e-5", "1e-4",
            "1e-3", "1e-2"]
    for eta in etas:
        cs.append(case("T3", "scale_plus_" + eta, "scale", 13, 160, eta=eta, states=("lowest", "closest"),
                       refs=("xi",)))
    for eta in etas:
        cs.append(case("T3", "noisy_s1_" + eta, "noisy", 13, 160, eta=eta, seed=1,
                       states=("lowest", "closest"), refs=("xi",)))
    for eta in ("1e-58", "1e-50", "1e-30", "1e-12", "1e-6", "1e-3"):
        cs.append(case("T3", "scale_minus_" + eta, "scale", 13, 160, eta="-" + eta,
                       states=("lowest", "closest"), refs=("xi",)))
        cs.append(case("T3", "noisy_s2_" + eta, "noisy", 13, 160, eta=eta, seed=2,
                       states=("lowest", "closest"), refs=("xi",)))
    cs.append(case("T3", "exact", "zeta", 13, 160, states=("lowest",), refs=("xi",), n_states_extra=10))
    # ---- T4: no arithmetic, c = 13 (and c = 20 for the first two)
    for c in (13, 20):
        cs.append(case("T4", "arch_only", "arch_only", c, 160 if c == 13 else 240,
                       states=("lowest", "closest"), refs=("xi", "gamma0")))
        cs.append(case("T4", "no_primes", "no_primes", c, 160 if c == 13 else 240,
                       states=("lowest", "closest"), refs=("xi", "gamma0")))
    cs.append(case("T4", "no_pole", "no_pole", 13, 160, states=("lowest", "closest"), refs=("xi", "gamma0")))
    for seed in range(1, 7):
        cs.append(case("T4", "cramer_s%d" % seed, "cramer", 13, 160, seed=seed,
                       states=("lowest", "closest"), refs=("xi", "gamma0")))
    # ---- K: checks of matrix size and precision
    for N in (40, 80, 120, 160):
        cs.append(case("K", "zeta", "zeta", 13, N))
    for N in (40, 80, 120, 160):
        cs.append(case("K", "dh", "dh", "30", N, q=5))
    for N in (80, 160):
        cs.append(case("K", "chi4", "chi4", 24, N, q=4))
    # more matrix sizes at d = 4, 5, 6: the fake zeta against the true odd character mod 4
    for N in (40, 80, 120, 160):
        cs.append(case("K", "dh", "dh", "20", N, q=5))
        cs.append(case("K", "chi4", "chi4", 16, N, q=4))
    for N in (40, 120):
        cs.append(case("K", "chi4", "chi4", 24, N, q=4))
    for N in (80, 160):
        cs.append(case("K", "dh", "dh", "25", N, q=5))
        cs.append(case("K", "chi4", "chi4", 20, N, q=4))
    # matrix size for the family: the true member and the pure fake
    for N in (120, 160):
        for t in ("0", "inf"):
            cs.append(case("K", "fam7_t" + t, "fam7", 56, N, q=7, t=t, states=("lowest", "closest")))
    for t in ("0", "inf"):
        cs.append(case("K", "fam7_t" + t, "fam7", 35, 120, q=7, t=t, states=("lowest", "closest")))
    cs.append(case("K", "dh", "dh", "30", 120, q=5, pfac=2.0))
    cs.append(case("K", "zeta", "zeta", 13, 120, pfac=2.0))
    cs.append(case("K", "noisy_s1_1e-30", "noisy", 13, 160, eta="1e-30", seed=1, states=("lowest", "closest"),
                   refs=("xi",), pfac=2.0))
    cs.append(case("K", "dh", "dh", "60", 240, q=5, states=("lowest", "closest"), pfac=2.0))
    return cs


# ------------------------------------------------------------------------------------------------
# reference functions on the critical line
# ------------------------------------------------------------------------------------------------
def lam_own(spec, t):
    """Lambda(1/2 + i t) of the run's own function; Riemann's xi (with s (s-1)/2) when there is a pole."""
    s = acb(arb(1) / 2, arb(t))
    v = cg.completed_L(spec, s)
    if spec.pole:
        v = v * s * (s - 1) / 2
    return v


def reference_values(spec, which, ts):
    """List of [ln |value|, sign] at the heights ts (sign None for the Gamma factor, which is not real)."""
    zeta = cg.zeta_spec()
    out = []
    for t in ts:
        if which == "own":
            v = lam_own(spec, t).real
        elif which == "xi":
            v = lam_own(zeta, t).real
        elif which == "gamma0":
            s = acb(arb(1) / 2, arb(t))
            v = abs(acb.pi() ** (-s / 2) * (s / 2).gamma())
        else:
            raise ValueError(which)
        out.append([float(abs(v).log()), None if which == "gamma0" else (1 if v > 0 else -1)])
    return out


def true_zeros_for(case_, spec, T):
    """Known zeros of the reference function below height T (floats), for matching the zeros of S.
    Returns (online, offline, source)."""
    kind = case_["kind"]
    if kind == "dh":
        z = json.load(open(RESULTS / "exp4" / "zeros" / "dh.json"))
        on = [g for g in z["online"] if g <= T]
        off = [p for p in z["offline"] if p[1] <= T]
        return on, off, "results/exp4/zeros/dh.json"
    if "xi" in case_["refs"] or kind == "zeta":
        with ccm.working_precision(128):
            on = []
            n = 1
            block = 64
            while True:
                zs = [float(z.imag.mid()) for z in acb.zeta_zeros(n, block)]
                on.extend(g for g in zs if g <= T)
                if zs[-1] > T:
                    break
                n += block
        return on, [], "flint acb.zeta_zeros"
    if spec.values is not None:
        on = cg.online_zeros(spec, 0.01, T, step=0.02)
        return on, [], "sign changes of the real function on the line (zeros off the line not searched)"
    return [], [], "none"


# ------------------------------------------------------------------------------------------------
# one run
# ------------------------------------------------------------------------------------------------
def sstr(x, digits=25):
    return arb(x).mid().str(digits, radius=False)


def log10abs(x):
    x = arb(x)
    if x == 0:
        return None
    return float(abs(x).log().mid()) / math.log(10)


def run_case(case_):
    path = OUT / (case_["id"] + ".json")
    if path.exists():
        return case_["id"], 0.0, "kept"
    t0 = time.time()
    N, prec = case_["N"], case_["prec"]
    if N > NMAX:
        raise ValueError("N above the limit of this script")
    spec = build_spec(case_)
    c = Fraction(case_["cutoff"])
    d = case_["d"]
    T_edge = 4 * math.pi * d
    out = dict(case_)
    out.update({"parity": spec.parity, "pole": spec.pole, "description": spec.description})
    with ccm.working_precision(prec):
        tab = cg.general_tables(spec, c, N)
        L = tab["L"]
        out["L"] = sstr(L, 40)
        out["weights"] = [[int(k) if not isinstance(k, arb) else float(k.mid()), float(arb(w).mid())]
                          for k, w in tab["weights"]]
        E, Om = ccm.parity_blocks(None, N, tab)
        Emid, Omid = cg._mid_mat(E), cg._mid_mat(Om)
        vals, R = acb_mat(Emid).eig(right=True, algorithm="approx")
        order = sorted(range(N + 1), key=lambda i: cg._SortKey(vals[i].real.mid()))
        ev_e = [arb(vals[i].real.mid()) for i in order]
        ev_o, _ = cg._approx_spectrum(Omid)
        t_eig = time.time() - t0
        out["even_eigs"] = [sstr(v, 15) for v in ev_e[:40]]
        out["odd_eigs"] = [sstr(v, 15) for v in ev_o[:6]]
        out["n_negative_even"] = sum(1 for v in ev_e if v < 0)
        out["n_negative_odd"] = sum(1 for v in ev_o if v < 0)
        out["lowest_is_even"] = bool(ev_e[0] < ev_o[0])
        out["max_even"] = sstr(ev_e[-1], 10)

        # which eigenvectors
        idx_low = 0
        idx_close = min(range(N + 1), key=lambda i: cg._SortKey(abs(ev_e[i])))
        want = {}
        for st in case_["states"]:
            i = idx_low if st == "lowest" else idx_close
            want.setdefault(i, []).append(st)
        for k in range(1, 1 + int(case_.get("n_states_extra", 0))):
            want.setdefault(k, []).append("even_%d" % k)
        out["index_closest"] = idx_close

        dd = 2 * arb.pi() / L
        sqrt2 = arb(2).sqrt()
        jmax = min(N, int(1.6 * T_edge / float(dd.mid())) + 2)     # ring points kept: up to x = 1.6
        ts = [dd * j for j in range(jmax + 1)]
        out["ring_t"] = [float(t.mid()) for t in ts]
        on, off, src = true_zeros_for(case_, spec, 1.3 * T_edge)
        out["true_zeros_online"] = on
        out["true_zeros_offline"] = off
        out["true_zeros_source"] = src

        states = []
        for i, labels in sorted(want.items()):
            x0 = arb_mat(N + 1, 1, [R[r, order[i]].real.mid() for r in range(N + 1)])
            x, xx, mu, r, steps = cg._polish(E, Emid, x0)
            others = [abs(ev_e[k] - mu) for k in range(N + 1) if k != i]
            gap = min(others, key=cg._SortKey)
            st = {"labels": labels, "index": i, "mu": sstr(mu, 30), "mu_log10": log10abs(mu),
                  "mu_sign": 1 if mu > 0 else -1, "residual_log10": log10abs(r) if not (r == 0) else None,
                  "gap_log10": log10abs(gap), "rqi_steps": steps,
                  "approx_eig_rel_diff_log10": log10abs((mu - ev_e[i]) / ev_e[i]) if not (mu - ev_e[i] == 0) else None}
            if x[0, 0] < 0:
                x = arb_mat(N + 1, 1, [-x[k, 0] for k in range(N + 1)])
            nrm = xx.sqrt()
            xi0 = x[0, 0] / nrm                                   # unit vector in the basis V_j
            xi = [xi0] + [x[k, 0] / (nrm * sqrt2) for k in range(1, N + 1)]
            st["xi0_unit"] = sstr(xi0, 30)
            st["ln_abs_F0_unit"] = float((L.sqrt() * abs(xi0)).log().mid())
            lnr, sgn = [], []
            for j in range(jmax + 1):
                rj = xi[j] / xi0
                if rj == 0:
                    lnr.append(None)
                    sgn.append(0)
                else:
                    lnr.append(float(abs(rj).log().mid()))
                    sgn.append((1 if rj > 0 else -1) * (-1 if j % 2 else 1))
            st["ring_ln_abs_F_over_F0"] = lnr
            st["ring_sign_F_over_F0"] = sgn
            # second moment of the height, <t^2> = sum_j t_j^2 xi_j^2 (unit vector)
            tall = [dd * j for j in range(N + 1)]
            st["t2_moment"] = float((2 * sum((tall[j] ** 2 * xi[j] ** 2 for j in range(1, N + 1)), arb(0))).mid())
            # zeros of S
            tot = xi[0] + 2 * sum(xi[1:], arb(0))
            st["sum_xi_over_xi0"] = float((tot / xi0).mid())
            try:
                xin = [v / tot for v in xi]
                zs, zinfo = cg.zeros_general(xin, L, certified_input=False)
                st["zeros_S"] = [[float(z.real.mid()), float(z.imag.mid())] for z in zs]
            except (ValueError, ZeroDivisionError) as exc:
                st["zeros_S"] = None
                st["zeros_S_error"] = str(exc)
            states.append(st)
        out["states"] = states
        t_states = time.time() - t0 - t_eig

    with ccm.working_precision(128):
        Lr = arb(out["L"])
        ts = [2 * arb.pi() * j / Lr for j in range(jmax + 1)]
        out["ref"] = {w: reference_values(spec, w, ts) for w in case_["refs"]}
    out["seconds"] = {"matrix_and_spectrum": t_eig, "states_and_zeros": t_states, "total": time.time() - t0}
    path.write_text(json.dumps(out))
    low = states[0]
    return case_["id"], time.time() - t0, "N = %d, %d bits, lowest even 1e%.1f (sign %+d)" % (
        N, prec, low["mu_log10"], low["mu_sign"])


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("workers=") and a != "reverse"]
    workers = int(dict(a.split("=") for a in sys.argv[1:] if a.startswith("workers=")).get("workers", WORKERS))
    workers = min(workers, 4)
    cases = all_cases()
    if args == ["list"]:
        for cs in cases:
            print(cs["id"], cs["prec"])
        return
    jobs = [cs for cs in cases if cs["group"] in args or cs["id"] in args]
    OUT.mkdir(parents=True, exist_ok=True)
    jobs.sort(key=lambda cs: -(cs["N"] ** 3 * cs["prec"] ** 1.6))
    if "reverse" in sys.argv[1:]:          # cheapest first (used for a second driver that meets the first one half-way)
        jobs.reverse()
    print("exp30 runs %s: %d jobs, %d workers, %s" % (" ".join(args), len(jobs), workers,
                                                      time.strftime("%Y-%m-%d %H:%M")), flush=True)
    if len(jobs) == 1:
        cid, sec, what = run_case(jobs[0])
        print("%s  %-36s %s  %.0f s" % (time.strftime("%H:%M"), cid, what, sec), flush=True)
        return
    with ProcessPoolExecutor(max_workers=min(workers, len(jobs))) as ex:
        futs = {ex.submit(run_case, j): j for j in jobs}
        for f in as_completed(futs):
            try:
                cid, sec, what = f.result()
                print("%s  %-36s %s  %.0f s" % (time.strftime("%H:%M"), cid, what, sec), flush=True)
            except Exception as exc:  # keep the other runs
                print("job %s failed: %r" % (futs[f]["id"], exc), flush=True)


if __name__ == "__main__":
    main()
