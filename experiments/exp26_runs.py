"""Experiment 26, part 1: the "one curve" law of experiment 24, tested on Dirichlet L-functions.

For a real primitive character chi of conductor q and parity a (and for zeta, as a control, through
the same code), at cut-off c = q d with d = 5, 8, 13, 20, this script computes

  - the lowest state xi of the Weil matrix (cg.general_tables + cg.ground_state_general, matrix size
    N = max(160, 4 d ln c), working precision at least 3.5 log2(1/eps) + 300 bits),
  - all zeros of S(z) = sum_j xi_j / (z - 2 pi j / L) for the MIDPOINT vector (ccm.ccm_zeros, at the
    full working precision; the balls are tight because the midpoint vector is exact),
  - the true zeros gamma of the L-function up to 1.15 x 4 pi d (sign changes of the real function on
    the line, refined with cg.refine_online_zero at the same precision, count checked with
    cg.count_zeros), and the float zeros up to 3 x 4 pi d (for the sum part of C_k),
  - for every true zero: the matched zero z of S, z - gamma, F'(z) for the unit vector,
    C_k = (z - gamma) z F'(z)^2 / eps, J_k = 1 + <t^2>/z^2 + <t^4>/z^4 + <t^6>/z^6 (an asymptotic
    series; the analysis script replaces it by the exact finite sum), the partial sum part of C_k,
    and Lambda'(gamma) (derivative in t of Lambda(1/2 + it)),
  - ln |Lambda(1/2 + i t_j)| at the ring points t_j = 2 pi j / L.

Lambda is cg.completed_L, (q/pi)^(s/2) Gamma((s+a)/2) L(s, chi); for zeta it is Riemann's xi(s) =
s (s-1)/2 pi^(-s/2) Gamma(s/2) zeta(s), as in experiment 24.

The zero errors are numerical (high precision, stability-checked by repeating cases at twice the
precision), not certified: the ground-state vector is certified as a ball, but the zeros are computed
for its midpoint.

Second mode (--eps): only the lowest eigenvalue and its vector, at matrix sizes N = kappa d ln c with
kappa = 4, 8, 16, 32, 64 (as far as the memory limit allows), and a scan over every whole d from 4 to
20 at kappa = 8 and 16. The lowest eigenvalue and the shape of the lowest state still change with the
matrix size (by 33% and 15% at kappa = 4 and 8, by 6% at 16, by 1% at 32), so the eigenvalue law and
the next term of the curve need the limit of a large matrix.

    PYTHONPATH=src ./.venv/bin/python experiments/exp26_runs.py
    PYTHONPATH=src ./.venv/bin/python experiments/exp26_runs.py --eps
    (one job alone, in this process, to measure its time and memory with /usr/bin/time -l:
     ... exp26_runs.py --job chi5_d8_c40_N320_p832      or      ... --eps --job eps_chi4_d13_c52_k8_N411_p448)

Third mode (--odd): the lowest eigenvalue of the ODD block and its vector (the lowest state that is
odd under V_n -> V_-n; its transform is odd in t). This is the "odd sector" of rStation paper 80.

    PYTHONPATH=src ./.venv/bin/python experiments/exp26_runs.py --odd

Outputs go to results/exp26/runs/. Part 2 is exp26_analysis.py.

MACHINE SAFETY (rules of 24 December 2026, after the crash of 17 December). Never more than WORKERS
processes; a job is started only while the estimated memory of all running jobs stays below
MEM_BUDGET_GB; a job whose own estimate is above JOB_CAP_GB is skipped; before a job is started that
brings the total above 1 GB, tools/memcheck.py is asked. The first version of this script used 8
workers and no memory limit, and its --eps mode queued matrix sizes up to N = 3300 (about 16 GB each).
"""
from __future__ import annotations

import bisect
import json
import math
import resource
import subprocess
import sys
import time
from concurrent.futures import FIRST_COMPLETED, ProcessPoolExecutor, wait

from flint import acb, arb, arb_mat

from zv import RESULTS
from zv import ccm
from zv import ccm_general as cg
from zv.ccm_family import real_character_values

OUT = RESULTS / "exp26" / "runs"
ROOT = RESULTS.parent
WORKERS = 4          # machine safety: never more than 4 compute processes (it was 8 on 17 December)
MEM_BUDGET_GB = 3.6  # the estimated memory of all jobs that run at the same time stays below this
JOB_CAP_GB = 3.6     # a single job with a larger estimate is skipped (make it smaller instead)
# both can be lowered on the command line (never raised): workers=2 budget=2.0
for _a in sys.argv[1:]:
    if _a.startswith("workers="):
        WORKERS = max(1, min(WORKERS, int(_a.split("=")[1])))
    if _a.startswith("budget="):
        MEM_BUDGET_GB = min(MEM_BUDGET_GB, float(_a.split("=")[1]))
        JOB_CAP_GB = min(JOB_CAP_GB, MEM_BUDGET_GB)

CHARS = {
    # name: (values chi(1..q), parity, conductor)
    "zeta": None,
    "chi3": (real_character_values(3), 1, 3),
    "chi4": ([1, 0, -1, 0], 1, 4),
    "chi5": (real_character_values(5), 0, 5),
    "chi7": (real_character_values(7), 1, 7),
    "chi8": ([1, 0, -1, 0, -1, 0, 1, 0], 0, 8),
}
DS = (5, 8, 13, 20)
# extra jobs: (name, d, precision factor, matrix-size factor)
EXTRA = [("chi3", 13, 2.0, 1.0), ("chi5", 8, 2.0, 1.0), ("chi4", 13, 1.0, 1.5),
         ("chi5", 8, 1.0, 2.0), ("zeta", 8, 1.0, 2.0)]          # the last two added on 24 December


def peak_gb():
    """Largest memory this process has used so far, in GB (macOS reports bytes)."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1073741824.0


def est_gb_full(N, prec):
    """Memory estimate of one full run: N^2 numbers of (80 + bits / 8) bytes, 17 copies at the peak.
    Measured with /usr/bin/time -l on 24 December 2026: N = 320 at 832 bits used 0.33 GB (chi5, d = 8)
    and 0.32 GB (zeta, d = 8); the formula gives 0.35 GB."""
    return FULL_BYTES_PER_ENTRY_COPY * N * N * (80 + prec / 8.0) / 1073741824.0 + 0.05


# number of copies of the matrix that a full run holds at its peak (from the measurement above)
FULL_BYTES_PER_ENTRY_COPY = 17.0


def memcheck(need_gb):
    """Ask tools/memcheck.py (system Python) whether need_gb more may be used now."""
    try:
        r = subprocess.run(["/usr/bin/python3", str(ROOT / "tools" / "memcheck.py"), "%.2f" % need_gb],
                           capture_output=True, text=True, timeout=60)
        return r.returncode == 0, r.stdout.strip()
    except Exception as exc:                      # no answer: do not start
        return False, "memcheck failed: %r" % exc


def run_jobs(jobs, fn, est, name_of):
    """Run fn(job) for all jobs in at most WORKERS fresh processes (one job per process, so that the
    memory of a finished job is given back), biggest first, never letting the sum of the memory
    estimates of the running jobs pass MEM_BUDGET_GB."""
    todo = sorted(jobs, key=lambda j: -est(j))
    skipped = [j for j in todo if est(j) > JOB_CAP_GB]
    for j in skipped:
        print("SKIPPED (estimate %.2f GB is above the cap of %.1f GB): %s" % (est(j), JOB_CAP_GB, name_of(j)), flush=True)
    todo = [j for j in todo if est(j) <= JOB_CAP_GB]
    running = {}
    waited = 0
    with ProcessPoolExecutor(max_workers=WORKERS, max_tasks_per_child=1) as ex:
        while todo or running:
            started = False
            if len(running) < WORKERS:
                used = sum(est(j) for j in running.values())
                for j in list(todo):
                    if used + est(j) <= MEM_BUDGET_GB or not running:
                        if used + est(j) > 1.0:
                            ok, msg = memcheck(used + est(j))
                            if not ok:
                                if any(used + est(k) <= 1.0 for k in todo):
                                    continue             # a smaller job needs no check: try it
                                if not running:
                                    waited += 1
                                    if waited > 90:
                                        print("memcheck said NO for 90 minutes; %d jobs not run" % len(todo), flush=True)
                                        todo = []
                                        break
                                    print("%s  waiting for memory (%s)" % (time.strftime("%H:%M"), msg), flush=True)
                                    time.sleep(60)
                                    started = True       # look again
                                break
                        todo.remove(j)
                        running[ex.submit(fn, j)] = j
                        started = True
                        break
            if started:
                continue
            if not running:
                break
            done, _ = wait(list(running), return_when=FIRST_COMPLETED)
            for f in done:
                j = running.pop(f)
                try:
                    job, sec, what = f.result()
                    print("%s  %-40s %s  %.0f s" % (time.strftime("%H:%M"), name_of(job), what, sec), flush=True)
                except Exception as exc:  # keep the other runs
                    print("job %s failed: %r" % (name_of(j), exc), flush=True)


def get_spec(name):
    if name == "zeta":
        return cg.zeta_spec()
    vals, a, q = CHARS[name]
    return cg.character_spec(name, vals, a, q)


def lam(spec, t):
    """Lambda(1/2 + i t) as a real arb (xi(1/2 + it) for zeta)."""
    s = acb(arb(1) / 2, arb(t))
    v = cg.completed_L(spec, s)
    if spec.pole:
        v = v * s * (s - 1) / 2
    return v


def lam_prime(spec, t, bits=320):
    """d/dt Lambda(1/2 + i t) by a central difference at `bits` bits (about 75 good digits)."""
    with ccm.working_precision(bits):
        t = arb(arb(t).mid())
        h = arb(2) ** (-90)
        return ((lam(spec, t + h) - lam(spec, t - h)) / (2 * h)).real


def sizes(name, d, pfac=1.0, nfac=1.0):
    q = 1 if name == "zeta" else CHARS[name][2]
    c = q * d
    N = max(160, math.ceil(4 * d * math.log(c)))
    N = int(round(N * nfac))
    bits_eps = 4 * math.pi * d / math.log(2)           # log2(1/e^{-4 pi d}): above log2(1/eps) here
    prec = 64 * math.ceil((3.5 * bits_eps + 300) / 64)
    prec = 64 * math.ceil(prec * pfac / 64)
    return q, c, N, prec


def tag(name, d, pfac, nfac):
    q, c, N, prec = sizes(name, d, pfac, nfac)
    return "%s_d%d_c%d_N%d_p%d" % (name, d, c, N, prec)


def sstr(x, digits):
    return arb(x).mid().str(digits, radius=False)


def one(job):
    name, d, pfac, nfac = job
    path = OUT / (tag(name, d, pfac, nfac) + ".json")
    if path.exists():
        return job, 0.0, "kept"
    t0 = time.time()
    spec = get_spec(name)
    q, c, N, prec = sizes(name, d, pfac, nfac)
    T_main = 1.15 * 4 * math.pi * d
    T_tail = 3.0 * 4 * math.pi * d
    attempts = []

    # ---------- true zeros (float) and count check
    zf = cg.online_zeros(spec, 0.25, T_tail + 5, step=0.02)
    nmain = sum(1 for g in zf if g <= T_main)
    t_count = 0.5 * (zf[nmain - 1] + zf[nmain]) if nmain < len(zf) else T_main
    count = cg.count_zeros(spec, 0.25, t_count)
    t_count2 = 0.5 * (zf[-2] + zf[-1])
    count2 = cg.count_zeros(spec, 0.25, t_count2)
    nfound2 = len(zf) - 1
    # no zero in (0, 0.25]: sign of the real function at the two ends
    with ccm.working_precision(96):
        low_ok = bool((cg.hardy_real(spec, arb("0.001")).real > 0) == (cg.hardy_real(spec, arb("0.25")).real > 0))
    t_zeros = time.time() - t0

    # ---------- ground state
    while True:
        try:
            with ccm.working_precision(prec):
                tab = cg.general_tables(spec, c, N)
                gs = cg.ground_state_general(tab)
            needed = 3.5 * float(-gs["eps"].mid().log() / math.log(2)) + 300 if gs["eps"] > 0 else 0
            if prec >= needed * pfac:
                attempts.append([prec, "ok", needed])
                break
            attempts.append([prec, "precision below rule", needed])
            prec = 64 * math.ceil(needed * pfac / 64)
        except (ValueError, ZeroDivisionError) as exc:
            attempts.append([prec, "failed: %s" % exc, None])
            prec = 64 * math.ceil(1.5 * prec / 64)
            if prec > 20000:
                raise
    t_gs = time.time() - t0 - t_zeros
    digits = int(prec * 0.30103) + 5
    out = {"spec": name, "description": spec.description, "conductor": q, "parity": spec.parity,
           "pole": spec.pole, "d": d, "cutoff": c, "N": N, "prec_bits": prec, "prec_factor": pfac,
           "N_factor": nfac, "attempts": attempts, "ground_state_parity": gs["parity"],
           "xi_certified": gs["xi_certified"], "note": "zero errors are numerical (midpoint vector, "
           "high precision), not certified"}
    with ccm.working_precision(prec):
        L = tab["L"]
        eps = gs["eps"]
        out.update({"L": sstr(L, digits), "eps": sstr(eps, 40), "eps_radius": eps.rad().str(3),
                    "sigma": sstr(gs["sigma"], 20),
                    "approx_even": [sstr(v, 20) for v in gs["approx_even"]],
                    "approx_odd": [sstr(v, 20) for v in gs["approx_odd"]],
                    "n_negative_even": gs["n_negative_even"], "n_negative_odd": gs["n_negative_odd"]})
        if gs["parity"] != "even":
            out["seconds"] = time.time() - t0
            path.write_text(json.dumps(out))
            return job, time.time() - t0, "ODD ground state, stopped"
        xm = [arb(x.mid()) for x in gs["xi"]]                         # sum_j xi_j = 1, exact midpoints
        out["xi_radius_max"] = max(float(x.rad()) for x in gs["xi"])
        out["xi"] = [sstr(x, digits) for x in xm]
        ssq = xm[0] ** 2 + 2 * sum((x * x for x in xm[1:]), arb(0))
        nrm = ssq.sqrt()
        dd = 2 * arb.pi() / L
        tn = [dd * n for n in range(N + 1)]
        tn2 = [t * t for t in tn]
        mom = [2 * sum((tn2[n] ** m * xm[n] ** 2 for n in range(1, N + 1)), arb(0)) / ssq for m in (1, 2, 3)]
        out["moments_t2_t4_t6"] = [sstr(m, 20) for m in mom]
        sqL = L.sqrt()
        out["F0_unit"] = sstr(sqL * xm[0] / nrm, 30)           # F(0) = sqrt(L) xi_0 / |xi|

        def S_and_dS(z):
            z = arb(z)
            z2 = z * z
            s = xm[0] / z
            ds = -xm[0] / z2
            for n in range(1, N + 1):
                den = z2 - tn2[n]
                s += xm[n] * 2 * z / den
                ds += xm[n] * (-2 * (z2 + tn2[n])) / (den * den)
            return s, ds

        def F_unit(z):
            s, ds = S_and_dS(z)
            sn = (z * L / 2).sin()
            return 2 * sn * s / (sqL * nrm), 2 * sn * ds / (sqL * nrm)

        # ---------- all zeros of S for the midpoint vector
        t1 = time.time()
        try:
            zs, zinfo = ccm.ccm_zeros(xm, L)
            out["zeros_of_S_method"] = "ccm.ccm_zeros on the midpoint vector (each zero certified for it)"
        except (ValueError, ZeroDivisionError) as exc:
            zs = None
            out["zeros_of_S_method"] = "Newton from each true zero (ccm_zeros failed: %s)" % exc
        t_zs = time.time() - t1

        # ---------- refine the true zeros below T_main at the working precision
        t1 = time.time()
        gam = []
        for g0 in zf[:nmain]:
            gb = cg.refine_online_zero(spec, g0, prec)
            gam.append(gb)
        t_ref = time.time() - t1
        zmids = [z.mid() for z in zs] if zs is not None else None
        zfl = [float(z) for z in zmids] if zs is not None else None

        # values of F at all known true zeros (refined below T_main, float above)
        gall = [arb(g.mid()) for g in gam] + [arb(g) for g in zf[nmain:]]
        e_all = [F_unit(g)[0] for g in gall]

        rows = []
        for k, gb in enumerate(gam):
            g = arb(gb.mid())
            if zs is not None:
                i = bisect.bisect_left(zfl, float(g))
                cand = [j for j in (i - 1, i) if 0 <= j < len(zs)]
                j = min(cand, key=lambda j: abs(zfl[j] - float(g)))
                z = arb(zmids[j])
                zrad = zs[j].rad().str(3)             # a string: as a float it underflows to 0.0
                zidx = j
            else:
                z = g
                for _ in range(200):
                    s, ds = S_and_dS(z)
                    step = s / ds
                    z = arb((z - step).mid())
                    if abs(step) < abs(z) * arb(2) ** (-(prec - 20)):
                        break
                zrad = None
                zidx = None
            err = z - g
            Fz, dFz = F_unit(z)
            C = err * z * dFz * dFz / eps
            J = 1 + mom[0] / z ** 2 + mom[1] / z ** 4 + mom[2] / z ** 6
            psum = arb(0)
            psum2 = arb(0)
            for jj, (gj, ej) in enumerate(zip(gall, e_all)):
                if jj == k:
                    continue
                term = ej * ej / (gj * gj - z * z)
                psum += term
                if float(gj) <= 2 * 4 * math.pi * d:
                    psum2 += term
            psum = 2 * z * z * psum / eps
            psum2 = 2 * z * z * psum2 / eps
            lp = lam_prime(spec, g)
            rows.append({
                "k": k + 1, "gamma": sstr(g, digits), "gamma_radius": gb.rad().str(3),
                "z": sstr(z, digits), "z_radius": zrad, "z_index": zidx,
                "signed_error": sstr(err, 25),
                "F_prime_unit": sstr(dFz, 25), "C": sstr(C, 20), "J": sstr(J, 20),
                "sum_part_to_3x": sstr(psum, 20), "sum_part_to_2x": sstr(psum2, 20),
                "Lambda_prime": sstr(lp, 25),
            })
        out["zeros"] = rows
        out["zeros_float_to_3x"] = [repr(g) for g in zf]
        out["count_check"] = {"t2": t_count, "count_argument_principle": count, "found_sign_changes": nmain,
                              "t2_tail": t_count2, "count_tail": count2, "found_tail": nfound2,
                              "no_zero_in_0_to_0.25": low_ok}
        if zs is not None:
            out["zeros_of_S_below_1.2x4pid"] = [sstr(z, 30) for z in zmids if float(z) < 1.2 * 4 * math.pi * d]

    # ---------- Lambda at the ring points (128 bits are plenty for logs)
    with ccm.working_precision(128):
        Lr = arb(out["L"])
        ring = []
        for j in range(N + 1):
            t = 2 * arb.pi() * j / Lr if j else arb(0)
            v = lam(spec, t).real
            ring.append([j, float(t), float(abs(v).log()), 1 if v > 0 else -1])
        out["ring"] = ring
        out["Lambda_half"] = sstr(lam(spec, 0).real, 25)
    out["seconds"] = {"true_zeros": t_zeros, "ground_state": t_gs, "zeros_of_S": t_zs,
                      "refine_true_zeros": t_ref, "total": time.time() - t0}
    out["peak_memory_gb"] = peak_gb()
    out["memory_estimate_gb"] = est_gb_full(N, prec)
    path.write_text(json.dumps(out))
    return job, time.time() - t0, "done (N = %d, %d bits, %d zeros, peak %.2f GB)" % (N, prec, len(rows), peak_gb())


# ------------------------------------------------------------------------------------------------
# eps and the lowest vector only, at matrix sizes N = kappa d ln c
# (the eigenvalue and the shape of the lowest state still change with N; see exp26_analysis.py, part 4)
# ------------------------------------------------------------------------------------------------
EPS_KAPPAS = (4, 8, 16, 32, 64)
EPS_NMAX = 1750                 # it was 3300 on 17 December (about 16 GB for one job)
EPS_LEAN_FROM = 420             # above this size only the even block is built (a third of the memory)
EPS_DS = {"zeta": (4, 5, 6, 8, 10, 13, 16, 20), "chi4": (4, 5, 6, 8, 10, 13, 16, 20),
          "chi5": (4, 5, 6, 8, 10, 13, 16, 20), "chi3": (5, 8, 13, 20), "chi7": (5, 8, 13, 20),
          "chi8": (5, 8, 13, 20)}
# a finer and longer list of sizes for a few small cases, to see HOW the eigenvalue converges in N
EPS_FINE = {("zeta", 5): (6, 12, 24, 48, 96, 128), ("zeta", 8): (6, 12, 24, 48, 96),
            ("chi4", 5): (6, 12, 24, 48, 96), ("chi4", 8): (6, 12, 24, 48),
            ("chi5", 5): (6, 12, 24, 48, 96), ("chi5", 8): (6, 12, 24, 48)}


# a scan over every whole d, to see how much the eigenvalue and the shape move from one cut-off to the next
EPS_SCAN_DS = tuple(range(4, 21))
EPS_SCAN_KAPPAS = (8, 16)


def eps_sizes(name, d, kappa):
    q = 1 if name == "zeta" else CHARS[name][2]
    c = q * d
    N = math.ceil(kappa * d * math.log(c))
    bits_eps = 4 * math.pi * d / math.log(2)
    prec = 64 * math.ceil((1.3 * bits_eps + 100 + 2 * math.log2(N)) / 64)
    return q, c, N, prec


def eps_tag(name, d, kappa):
    q, c, N, prec = eps_sizes(name, d, kappa)
    return "eps_%s_d%d_c%d_k%d_N%d_p%d" % (name, d, c, kappa, N, prec)


def est_gb_eps(name, d, kappa):
    """Memory estimate of one eps-only job: number of matrix copies at the peak times N^2 times the
    size of one number (80 + bits / 8 bytes). Measured with /usr/bin/time -l on 24 December 2026:
    both blocks, N = 411 at 448 bits: 0.42 GB (19.5 copies); even block only, N = 689 at 320 bits:
    0.42 GB after three solves (7.8 copies; the approximate solve needs about 5 copies for a moment
    and every further solve adds some)."""
    q, c, N, prec = eps_sizes(name, d, kappa)
    copies = EPS_COPIES_LEAN if N > EPS_LEAN_FROM else EPS_COPIES_FULL
    return copies * N * N * (80 + prec / 8.0) / 1073741824.0 + 0.05


EPS_COPIES_FULL = 20.0
EPS_COPIES_LEAN = 9.0


def even_block_mid(tab):
    """Even block of the matrix, midpoints only, filled entry by entry with the formulas of
    ccm.parity_blocks (no odd block, no Python lists of rows). Returns (matrix, largest radius of
    an entry): every symmetric matrix inside the ball matrix is within (N + 1) x radius of it."""
    N = tab["N"]
    B, diag = ccm._entry_tables(tab)
    u, v, pref = tab["u"], tab["v"], tab["pref"]
    sqrt2 = arb(2).sqrt()

    def tau(n, m):  # n >= 0, any m
        am = abs(m)
        sg = -1 if m < 0 else 1
        val = pref * (u[n] * u[am] - v[n] * sg * v[am])
        if n == m:
            return val + diag[n]
        return val + (B[n] - sg * B[am]) / (n - m)

    M = arb_mat(N + 1, N + 1)
    maxrad = arb(0)

    def put(i, j, val):
        nonlocal maxrad
        r = val.rad()
        if r > maxrad:
            maxrad = r
        mid = arb(val.mid())
        M[i, j] = mid
        if i != j:
            M[j, i] = mid

    put(0, 0, tau(0, 0))
    for n in range(1, N + 1):
        put(0, n, sqrt2 * tau(0, n))
    for n in range(1, N + 1):
        for m in range(n, N + 1):
            put(n, m, tau(n, m) + tau(n, -m))
    return M, maxrad


def eps_only(job):
    """Lowest eigenvalue of the even block only: inverse iteration (approximate solves at zero shift)
    from the constant vector, then the Rayleigh quotient mu and the residual r: some eigenvalue of
    the even block lies in [mu - r - e, mu + r + e], e = "matrix_radius_bound". Not a certificate
    that it is the lowest of the whole matrix; the full runs certify that at kappa = 4, and for
    N <= EPS_LEAN_FROM the lowest eigenvalue of the odd block is also computed here."""
    name, d, kappa = job
    path = OUT / (eps_tag(name, d, kappa) + ".json")
    if path.exists():
        return job, 0.0, "kept"
    t0 = time.time()
    spec = get_spec(name)
    q, c, N, prec = eps_sizes(name, d, kappa)
    lean = N > EPS_LEAN_FROM
    with ccm.working_precision(prec):
        tab = cg.general_tables(spec, c, N)
        n = N + 1
        if lean:
            Emid, maxrad = even_block_mid(tab)
            E = Emid
            bound = arb(((N + 1) * maxrad).abs_upper())
            iters = 3                         # every step gains at least 5 digits (see rel_change_last_step)
        else:
            E, O = ccm.parity_blocks(None, N, tab)
            Emid = cg._mid_mat(E)
            bound = arb(0)                    # the residual below is computed with the ball matrix
            iters = 5
        x = cg._normalised_mid(arb_mat(n, 1, [1] * n))
        mus = []
        for _ in range(iters):
            y = Emid.solve(x, algorithm="approx")
            x = cg._normalised_mid(y)
            xx, mu, r = cg._rayleigh(E, x)
            mus.append(mu)
        # unit vector in the basis V_j: u_0 = x_0, u_{+-j} = x_j / sqrt2
        s2 = arb(2).sqrt()
        if x[0, 0] < 0:
            x = arb_mat(n, 1, [-x[i, 0] for i in range(n)])
        u = [x[0, 0]] + [x[i, 0] / s2 for i in range(1, n)]
        L = tab["L"]
        dd = 2 * arb.pi() / L
        mom = [2 * sum(((dd * j) ** (2 * m) * u[j] ** 2 for j in range(1, n)), arb(0)) for m in (1, 2, 3)]
        out = {"spec": name, "d": d, "cutoff": c, "kappa": kappa, "N": N, "prec_bits": prec,
               "method": "even block only, midpoint matrix" if lean else "both blocks (ccm.parity_blocks)",
               "eps": sstr(mu, 30), "residual": r.str(3), "relative_residual": float(r / abs(mu.mid())),
               "matrix_radius_bound": bound.str(3), "relative_matrix_radius_bound": float(bound / abs(mu.mid())),
               "rel_change_last_step": float(abs(mus[-1] - mus[-2]).mid() / abs(mus[-1].mid())),
               "L": sstr(L, 40), "u": [sstr(v, 60) for v in u], "moments_t2_t4_t6": [sstr(m, 20) for m in mom]}
        if not lean:
            # lowest eigenvalue of the odd block (parity check)
            Omid = cg._mid_mat(O)
            xo = cg._normalised_mid(arb_mat(N, 1, [1] * N))
            for _ in range(4):
                xo = cg._normalised_mid(Omid.solve(xo, algorithm="approx"))
            _, muo, ro = cg._rayleigh(O, xo)
            out["lowest_odd"] = sstr(muo, 20)
            out["even_below_odd"] = bool(mu + r < muo - ro)
        out["seconds"] = time.time() - t0
        out["peak_memory_gb"] = peak_gb()
        out["memory_estimate_gb"] = est_gb_eps(name, d, kappa)
    path.write_text(json.dumps(out))
    return job, time.time() - t0, "eps %s (rel. residual %.1e, peak %.2f GB)" % (
        mp_short(out["eps"]), out["relative_residual"], out["peak_memory_gb"])


# ------------------------------------------------------------------------------------------------
# the lowest state of the odd block (the "odd sector"): eigenvalue and vector
# ------------------------------------------------------------------------------------------------
ODD_KAPPAS = (4, 8, 16, 32)
ODD_NMAX = 720                  # kappa = 4 and 8 for every d; larger kappa only while N <= ODD_NMAX


def odd_block_mid(tab):
    """Odd block of the matrix (N x N, basis o_n = (V_n - V_-n)/sqrt2, n = 1..N), midpoints only:
    O[n, m] = tau[n, m] - tau[n, -m], the formulas of ccm.parity_blocks. Returns (matrix, largest
    radius of an entry)."""
    N = tab["N"]
    B, diag = ccm._entry_tables(tab)
    u, v, pref = tab["u"], tab["v"], tab["pref"]

    def tau(n, m):  # n >= 0, any m
        am = abs(m)
        sg = -1 if m < 0 else 1
        val = pref * (u[n] * u[am] - v[n] * sg * v[am])
        if n == m:
            return val + diag[n]
        return val + (B[n] - sg * B[am]) / (n - m)

    M = arb_mat(N, N)
    maxrad = arb(0)
    for n in range(1, N + 1):
        for m in range(n, N + 1):
            val = tau(n, m) - tau(n, -m)
            r = val.rad()
            if r > maxrad:
                maxrad = r
            mid = arb(val.mid())
            M[n - 1, m - 1] = mid
            if n != m:
                M[m - 1, n - 1] = mid
    return M, maxrad


def odd_tag(name, d, kappa):
    q, c, N, prec = eps_sizes(name, d, kappa)
    return "odd_%s_d%d_c%d_k%d_N%d_p%d" % (name, d, c, kappa, N, prec)


def est_gb_odd(name, d, kappa):
    q, c, N, prec = eps_sizes(name, d, kappa)
    return EPS_COPIES_LEAN * N * N * (80 + prec / 8.0) / 1073741824.0 + 0.05


def odd_only(job):
    """Lowest eigenvalue of the odd block: inverse iteration (approximate solves at zero shift, four
    steps from the constant vector), then the Rayleigh quotient mu and the residual r: some
    eigenvalue of the odd block lies in [mu - r - e, mu + r + e], e = "matrix_radius_bound". Not a
    certificate that it is the lowest one; the full runs list the lowest eigenvalues of both blocks
    (approx_odd) and agree. The vector "w" is the unit vector in the basis o_n, n = 1..N; the
    transform of the state at the ring point t_n = 2 pi n / L is proportional to (-1)^n w_n."""
    name, d, kappa = job
    path = OUT / (odd_tag(name, d, kappa) + ".json")
    if path.exists():
        return job, 0.0, "kept"
    t0 = time.time()
    spec = get_spec(name)
    q, c, N, prec = eps_sizes(name, d, kappa)
    with ccm.working_precision(prec):
        tab = cg.general_tables(spec, c, N)
        Omid, maxrad = odd_block_mid(tab)
        bound = arb((N * maxrad).abs_upper())
        x = cg._normalised_mid(arb_mat(N, 1, [1] * N))
        mus = []
        for _ in range(4):
            y = Omid.solve(x, algorithm="approx")
            x = cg._normalised_mid(y)
            xx, mu, r = cg._rayleigh(Omid, x)
            mus.append(mu)
        if x[0, 0] < 0:
            x = arb_mat(N, 1, [-x[i, 0] for i in range(N)])
        out = {"spec": name, "d": d, "cutoff": c, "kappa": kappa, "N": N, "prec_bits": prec,
               "method": "odd block only, midpoint matrix",
               "mu_odd": sstr(mu, 30), "residual": r.str(3), "relative_residual": float(r / abs(mu.mid())),
               "matrix_radius_bound": bound.str(3), "relative_matrix_radius_bound": float(bound / abs(mu.mid())),
               "rel_change_last_step": float(abs(mus[-1] - mus[-2]).mid() / abs(mus[-1].mid())),
               "L": sstr(tab["L"], 40), "w": [sstr(x[i, 0], 60) for i in range(N)]}
        out["seconds"] = time.time() - t0
        out["peak_memory_gb"] = peak_gb()
        out["memory_estimate_gb"] = est_gb_odd(name, d, kappa)
    path.write_text(json.dumps(out))
    return job, time.time() - t0, "mu_odd %s (rel. residual %.1e, peak %.2f GB)" % (
        mp_short(out["mu_odd"]), out["relative_residual"], out["peak_memory_gb"])


def odd_jobs():
    jobs = []
    for name in EPS_DS:
        for d in EPS_SCAN_DS:
            for k in ODD_KAPPAS:
                if k <= 8 or eps_sizes(name, d, k)[2] <= ODD_NMAX:
                    jobs.append((name, d, k))
    return jobs


def main_odd(args):
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = odd_jobs()
    if "--job" in args:
        want = args[args.index("--job") + 1]
        job = [j for j in jobs if odd_tag(*j) == want][0]
        print("one job in this process: %s, estimate %.2f GB" % (want, est_gb_odd(*job)), flush=True)
        print(odd_only(job), flush=True)
        return
    only = [a for a in args if not a.startswith("-") and "=" not in a]
    if only:
        jobs = [j for j in jobs if j[0] in only or odd_tag(*j) in only]
    if "--list" in args:
        for j in sorted(jobs, key=lambda j: -est_gb_odd(*j)):
            print("  %-40s estimate %.2f GB%s" % (odd_tag(*j), est_gb_odd(*j), "  (exists)" if (OUT / (odd_tag(*j) + ".json")).exists() else ""))
        return
    jobs = [j for j in jobs if not (OUT / (odd_tag(*j) + ".json")).exists()]
    print("exp26 odd-block runs: %d jobs, at most %d workers and %.1f GB (estimated) at a time, %s" % (
        len(jobs), WORKERS, MEM_BUDGET_GB, time.strftime("%Y-%m-%d %H:%M")), flush=True)
    run_jobs(jobs, odd_only, lambda j: est_gb_odd(*j), lambda j: odd_tag(*j))
    print("odd-block runs finished %s" % time.strftime("%Y-%m-%d %H:%M"), flush=True)


def mp_short(text):
    """'3.0387101229550e-66' -> '3.03871e-66'."""
    m, _, e = text.partition("e")
    return m[:7] + ("e" + e if e else "")


def eps_jobs():
    jobs = []
    for name, ds in EPS_DS.items():
        for d in ds:
            for k in EPS_KAPPAS + EPS_FINE.get((name, d), ()):
                if eps_sizes(name, d, k)[2] <= EPS_NMAX:
                    jobs.append((name, d, k))
    for name in EPS_DS:
        for d in EPS_SCAN_DS:
            for k in EPS_SCAN_KAPPAS:
                if (name, d, k) not in jobs and eps_sizes(name, d, k)[2] <= EPS_NMAX:
                    jobs.append((name, d, k))
    return jobs


def main_eps(args):
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = eps_jobs()
    if "--job" in args:
        want = args[args.index("--job") + 1]
        job = [j for j in jobs if eps_tag(*j) == want][0]
        print("one job in this process: %s, estimate %.2f GB" % (want, est_gb_eps(*job)), flush=True)
        print(eps_only(job), flush=True)
        return
    only = [a for a in args if not a.startswith("-") and "=" not in a]
    if only:
        jobs = [j for j in jobs if j[0] in only or eps_tag(*j) in only]
    if "--list" in args:
        for j in sorted(jobs, key=lambda j: -est_gb_eps(*j)):
            print("  %-40s estimate %.2f GB%s" % (eps_tag(*j), est_gb_eps(*j), "  (exists)" if (OUT / (eps_tag(*j) + ".json")).exists() else ""))
        return
    jobs = [j for j in jobs if not (OUT / (eps_tag(*j) + ".json")).exists()]
    print("exp26 eps-only runs: %d jobs, at most %d workers and %.1f GB (estimated) at a time, %s" % (
        len(jobs), WORKERS, MEM_BUDGET_GB, time.strftime("%Y-%m-%d %H:%M")), flush=True)
    run_jobs(jobs, eps_only, lambda j: est_gb_eps(*j), lambda j: eps_tag(*j))
    print("eps-only runs finished %s" % time.strftime("%Y-%m-%d %H:%M"), flush=True)


def main():
    args = sys.argv[1:]
    if "--eps" in args:
        return main_eps([a for a in args if a != "--eps"])
    if "--odd" in args:
        return main_odd([a for a in args if a != "--odd"])
    OUT.mkdir(parents=True, exist_ok=True)
    jobs = [(n, d, 1.0, 1.0) for n in CHARS for d in DS] + EXTRA
    est = lambda j: est_gb_full(sizes(*j)[2], sizes(*j)[3])
    if "--job" in args:
        want = args[args.index("--job") + 1]
        job = [j for j in jobs if tag(*j) == want][0]
        print("one job in this process: %s, estimate %.2f GB" % (want, est(job)), flush=True)
        print(one(job), flush=True)
        return
    only = [a for a in args if not a.startswith("-") and "=" not in a]
    if only:
        jobs = [j for j in jobs if j[0] in only or tag(*j) in only]
    if "--list" in args:
        for j in sorted(jobs, key=lambda j: -est(j)):
            print("  %-34s estimate %.2f GB%s" % (tag(*j), est(j), "  (exists)" if (OUT / (tag(*j) + ".json")).exists() else ""))
        return
    jobs = [j for j in jobs if not (OUT / (tag(*j) + ".json")).exists()]
    print("exp26 runs: %d jobs, at most %d workers and %.1f GB (estimated) at a time, %s" % (
        len(jobs), WORKERS, MEM_BUDGET_GB, time.strftime("%Y-%m-%d %H:%M")), flush=True)
    for j in sorted(jobs, key=lambda j: -est(j)):
        print("  %-34s estimate %.2f GB" % (tag(*j), est(j)), flush=True)
    run_jobs(jobs, one, est, lambda j: tag(*j))
    print("runs finished %s" % time.strftime("%Y-%m-%d %H:%M"), flush=True)


if __name__ == "__main__":
    main()
