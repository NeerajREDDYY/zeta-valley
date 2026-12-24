"""Experiment 31, task B: the zeros of the transform F against the zeta zeros, at high precision.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_zeros.py run 64:544 80:704
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_zeros.py check 64:544 80:704
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_zeros.py xiprime 1200

"run"     is the pipeline of experiment 28 (exp28_zeros.run), used unchanged, with the folders of
          the exp28 tools pointed at results/exp31/runs: it needs gs_c<c>_N<N>.json there (written
          by exp31_ground.py) and writes zeros_c<c>_N<N>.json (every zero of F up to 1.15 x 4 pi c
          next to its zeta zero, with delta = z - gamma, F', F(gamma), C_k and I_k),
          weights_c<c>_N<N>.npy (F(gamma)^2 at the first 100,000 zeta zeros) and far_c<c>_N<N>.npz.
          The working precision is "prec_bits" of the gs file: at least 3.5 log2(1/eps) + 300 bits.
          The zeros of F are always found with the scan of exp28_common (no slow library finder).
"check"   stability checks on a sample of zeros (the first, and the ones nearest to x = 0.3, 0.6,
          0.9, 0.97 with x = gamma / (4 pi c)):
          (a) everything again at a higher precision (+ 2048 bits), zeta zeros included;
          (b) the input vector rounded to fewer decimal digits (how many input digits matter);
          (c) a bound from the stored error radius of the vector: |change of z| <= r sum_j 1/|z - t_j| / |S'(z)|.
          Output: results/exp31/runs/check_c<c>_N<N>.json
"first"   only the first zero: delta_1 = z_1 - gamma_1 and delta_1 / eps (for the section on
          Groskin's ratio; works for matrices of any size). Output: results/exp31/runs/first_c<c>_N<N>.json
"xiprime" ln |Xi'(gamma_k)| for the first k zeta zeros (results/exp31/runs/xi_prime_table.json).

All numbers are numerical (high precision, with the checks above); they are not certified.
"""
from __future__ import annotations

import json
import math
import sys
import time

from flint import acb, arb, ctx

import exp28_common as cm
import exp31_common as ec

cm.RUNS = ec.RUNS                      # the exp28 tools read and write in results/exp31/runs
import exp28_zeros as ez  # noqa: E402

ez.SCAN_FROM = 0                       # always the scan + Newton finder


def say(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(ec.OUT / "run_zeros.log", "a") as f:
        f.write(line + "\n")


def run(c, N):
    t0 = time.time()
    ez.run(c, N)
    d = json.load(open(ec.RUNS / ("zeros_c%d_N%d.json" % (c, N))))
    rows = d["rows"]
    say("zeros c=%d N=%d: %d bits (rule asks %d), %d zeros of F found by the scan, %d compared with zeta zeros, "
        "first error %s, worst relative radius of an error %.1e, %.0f s, peak %.2f GB" % (
            c, N, d["prec_bits"], d["prec_bits_needed_by_rule"], d["zeros_of_F_total"], len(rows),
            rows[0]["delta"][:12] + rows[0]["delta"][rows[0]["delta"].find("e"):],
            max(r["delta_rel_radius"] for r in rows), time.time() - t0, cm.peak_gb()))


def first(c, N):
    """The first zero only: z_1, delta_1 = z_1 - gamma_1, delta_1 / eps, C_1, I_1. For matrices of any size.
    The scan of exp28_common brackets every zero of S (it must find N of them); the lowest one is z_1."""
    t0 = time.time()
    path = ec.RUNS / ("first_c%d_N%d.json" % (c, N))
    if path.exists():
        return
    zeros, total = cm.scan_zeros(c, N, 16.0)
    G = cm.Ground(c, N)
    ctx.prec = G.prec
    z = zeros[0]
    g = acb.zeta_zero(1).imag
    delta = z - g
    f1, _ = G.F_d1_d2_at_zero(z)
    fg = G.F(g)
    c_meas = delta * z * f1 * f1 / G.eps
    c_exact = 2 * z * z * fg * fg / (G.eps * (z * z - g * g))
    out = {"cutoff": c, "N": N, "N_over_Nstar": N / ec.n_star(c), "prec_bits": G.prec,
           "prec_bits_needed_by_rule": cm.needed_bits(G.eps_log2),
           "zeros_of_S_found_by_the_scan": total, "all_zeros_found": bool(total == N),
           "eps": cm.s40(G.eps), "z1": z.mid().str(40, radius=False), "delta1": cm.s40(delta),
           "delta1_rel_radius": cm.rel_radius(delta),
           "delta1_over_eps": cm.s40(delta / G.eps), "F1": cm.s40(f1),
           "C_meas": cm.s40(c_meas), "C_exact": cm.s40(c_exact), "I": cm.s40(G.I_closed(z)),
           "Kn": float((arb(ec.ln_abs_Xi(0) * 2).exp() / (G.L * G.xi[0] * G.xi[0])).mid()),
           "seconds": time.time() - t0}
    path.write_text(json.dumps(out, indent=1))
    say("first zero c=%d N=%d (N/N* = %.3f): %d bits (rule asks %d), scan found %d zeros of S (N = %d), eps = %s, "
        "delta_1 = %s, delta_1/eps = %s, C_1 = %s, %.0f s" % (
            c, N, N / ec.n_star(c), G.prec, out["prec_bits_needed_by_rule"], total, N, out["eps"][:10] + out["eps"][out["eps"].find("e"):],
            out["delta1"][:10] + out["delta1"][out["delta1"].find("e"):], out["delta1_over_eps"][:12], out["C_exact"][:10], out["seconds"]))


def _delta_at(G, z_start, k):
    """delta_k = z_k - gamma_k with the vector and the precision of the Ground object G."""
    ctx.prec = G.prec
    z = G.newton_zero(z_start)
    g = acb.zeta_zero(k).imag
    return z - g, z


def check(c, N):
    t0 = time.time()
    name = "c%d_N%d" % (c, N)
    d = json.load(open(ec.RUNS / ("zeros_%s.json" % name)))
    gs = json.load(open(ec.RUNS / ("gs_%s.json" % name)))
    prec = d["prec_bits"]
    rows = d["rows"]
    edge = 4 * math.pi * c
    xs = [float(r["gamma"][:20]) / edge for r in rows]
    sample = sorted({0} | {min(range(len(rows)), key=lambda i: abs(xs[i] - v)) for v in (0.3, 0.6, 0.9, 0.97)})
    out = {"cutoff": c, "N": N, "prec_bits": prec, "higher_prec_bits": prec + 2048, "sample": []}
    # (a) higher precision
    ctx.prec = prec + 2048
    Gh = cm.Ground(c, N, prec=prec + 2048)
    # (b) rounded input
    digits_all = len(gs["xi_unit"][0].split("e")[0].replace("-", "").replace(".", "").lstrip("0"))
    src_digits = gs.get("source_digits") or digits_all
    eps_digits = -float(arb(gs["eps"]).log().mid()) / math.log(10)
    cuts = [int(src_digits - 30), int(src_digits - 80), int(eps_digits + 60), int(eps_digits + 20)]
    rounded = {}
    for nd in cuts:
        ctx.prec = prec
        Gr = cm.Ground(c, N, prec=prec)
        xi = [arb(arb(v).mid().str(nd, radius=False)) for v in gs["xi_unit"]]
        Gr.xi = xi
        Gr.A0 = xi[0] + 2 * sum(xi[1:], arb(0))
        Gr.cn = [2 * xi[n] * Gr.p[n] for n in range(N + 1)]
        rounded[nd] = Gr
    # (c) radius of the stored vector, in the unit-norm scaling
    ctx.prec = prec
    G = cm.Ground(c, N, prec=prec)
    rad = gs.get("xi_max_radius")
    if gs.get("source"):
        # the coordinator's vector is normalised to "sum of all xi_j = 1"; its radius must be divided by the norm
        raw = json.load(open(ec.RESULTS.parent / gs["source"]))
        ctx.prec = 256
        v = [arb(s) for s in raw["xi"]]
        nrm = float(abs((v[0] * v[0] + 2 * sum((a * a for a in v[1:]), arb(0))).sqrt()).log().mid())
        rad_unit_ln = math.log(rad) - nrm if rad and rad > 0 else None
    else:
        rad_unit_ln = math.log(rad) if rad and rad > 0 else None
    out["ln_radius_of_unit_vector"] = rad_unit_ln
    out["digits_in_gs_file"] = digits_all
    out["digits_with_information"] = src_digits
    for i in sample:
        r = rows[i]
        k = r["k"]
        ctx.prec = prec
        z0 = arb(r["z"])
        d0 = arb(r["delta"])
        dh, zh = _delta_at(Gh, z0, k)
        rec = {"k": k, "x": xs[i], "delta": r["delta"][:25] + r["delta"][r["delta"].find("e"):] if "e" in r["delta"] else r["delta"][:25],
               "rel_change_at_higher_precision": float(abs(dh / d0 - 1).mid())}
        rec["rel_change_with_rounded_input"] = {}
        for nd, Gr in rounded.items():
            dr, _ = _delta_at(Gr, z0, k)
            rec["rel_change_with_rounded_input"][str(nd)] = float(abs(dr / d0 - 1).mid())
        if rad_unit_ln is not None:
            ctx.prec = prec
            z = arb(r["z"])
            ssum = 1 / abs(z)
            for n in range(1, N + 1):
                ssum = ssum + 1 / abs(z - G.t[n]) + 1 / abs(z + G.t[n])
            s1 = abs(G.S_d1(z))
            rec["bound_rel_change_from_vector_radius"] = math.exp(
                rad_unit_ln + float(ssum.log().mid()) - float(s1.log().mid()) - float(abs(d0).log().mid()))
        out["sample"].append(rec)
    out["seconds"] = time.time() - t0
    (ec.RUNS / ("check_%s.json" % name)).write_text(json.dumps(out, indent=1))
    say("check c=%d N=%d: %d zeros; largest relative change of an error at %d bits instead of %d: %.1e; "
        "with the input rounded to %s digits: %s; bound from the vector radius: %s; %.0f s" % (
            c, N, len(sample), prec + 2048, prec, max(s["rel_change_at_higher_precision"] for s in out["sample"]),
            "/".join(str(v) for v in cuts),
            "/".join("%.1e" % max(s["rel_change_with_rounded_input"][str(v)] for s in out["sample"]) for v in cuts),
            "%.1e" % max(s["bound_rel_change_from_vector_radius"] for s in out["sample"]) if rad_unit_ln is not None else "no radius",
            out["seconds"]))


def main():
    ec.RUNS.mkdir(parents=True, exist_ok=True)
    mode, jobs = sys.argv[1], sys.argv[2:]
    if mode == "xiprime":
        t0 = time.time()
        ec.xi_prime_table(int(jobs[0]))
        say("xi_prime_table: %d zeros, %.0f s" % (int(jobs[0]), time.time() - t0))
        return
    for a in jobs:
        c, N = [int(v) for v in a.split(":")]
        if mode == "run":
            run(c, N)
        elif mode == "check":
            check(c, N)
        elif mode == "first":
            first(c, N)


if __name__ == "__main__":
    main()
