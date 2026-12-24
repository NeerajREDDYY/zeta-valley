"""Experiment 31, ground states: small extra runs, and the new large cut-offs in the format of experiment 28.

    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_ground.py run 9:44:1024 16:98:1024
    PYTHONPATH=src:experiments ./.venv/bin/python experiments/exp31_ground.py convert 64:544 80:704

"run"      computes the certified ground state of (cut-off : N : bits) with the project library
           (through exp28_common.compute_ground, which stores the unit-norm vector with all digits)
           and writes results/exp31/runs/gs_c<c>_N<N>.json. The jobs run one after the other.
           Before a job that needs more than 1 GB (estimate 0.8 GB x (N/480)^2 x (bits/1024)) the
           script asks tools/memcheck.py and waits up to 20 minutes (EXP31_WAIT_MIN) for an OK; a job above
           EXP31_MAX_GB (default 3.3) is refused. Above c = 50 only matrices smaller than
           0.9 N* are allowed (they are needed for section "Groskin's ratio" of the report); the
           full-size ones are computed by the coordinator.
"convert"  reads a large ground state computed by the coordinator (results/exp25/runs/c<c>_N<N>.json,
           700 digits, not normalised), divides by the norm and writes the same file format, with
           "prec_bits" = the working precision for the zeros: 3.5 log2(1/eps) + 300 bits, rounded up
           to a multiple of 64. The stored vector then has all digits of that precision, but only
           the 700 digits of the input carry information.

Log: results/exp31/run_ground.log
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys
import time

from flint import arb, ctx

import exp28_common as cm
import exp31_common as ec

cm.RUNS = ec.RUNS                      # exp28 tools now read and write in results/exp31/runs
MAX_GB = float(os.environ.get("EXP31_MAX_GB", "3.3"))
LOG = ec.OUT / "run_ground.log"
ROOT = ec.RESULTS.parent


def say(msg):
    line = time.strftime("%Y-%m-%d %H:%M:%S ") + msg
    print(line, flush=True)
    with open(LOG, "a") as f:
        f.write(line + "\n")


def estimate_gb(N, prec):
    return 0.8 * (N / 480.0) ** 2 * (prec / 1024.0)


def room_for(gb, minutes=float(os.environ.get("EXP31_WAIT_MIN", "20"))):
    t0 = time.time()
    while True:
        r = subprocess.run(["/usr/bin/python3", str(ROOT / "tools" / "memcheck.py"), "%.2f" % gb], capture_output=True, text=True)
        if r.returncode == 0:
            return True, r.stdout.strip()
        if time.time() - t0 > minutes * 60:
            return False, r.stdout.strip()
        time.sleep(60)


def run(c, N, prec):
    path = cm.gs_path(c, N)
    if path.exists():
        say("c=%d N=%d: kept (%s)" % (c, N, path.name))
        return
    if c > 50 and N > 0.9 * ec.n_star(c):
        say("c=%d N=%d: NOT RUN (full-size matrices above c = 50 are computed by the coordinator)" % (c, N))
        return
    need = estimate_gb(N, prec)
    if need > MAX_GB:
        say("c=%d N=%d prec=%d: NOT RUN, estimate %.1f GB is above the limit %.1f GB" % (c, N, prec, need, MAX_GB))
        return
    if need > 1.0:
        ok, text = room_for(need)
        if not ok:
            say("c=%d N=%d prec=%d: NOT RUN, memcheck said: %s" % (c, N, prec, text))
            return
    try:
        d = cm.compute_ground(c, N, prec)
    except (ValueError, ZeroDivisionError) as exc:
        say("c=%d N=%d prec=%d: FAILED (%s)" % (c, N, prec, exc))
        return
    say("c=%d N=%d prec=%d: eps = %s, N/N* = %.3f, %.0f s, peak %.2f GB (estimate %.2f GB), vector radius %.1e" % (
        c, N, prec, d["eps"][:14] + d["eps"][d["eps"].find("e"):], N / ec.n_star(c), d["seconds"], d["peak_memory_gb"], need, d["xi_max_radius"]))


def convert(c, N):
    src = ec.RESULTS / "exp25" / "runs" / ("c%d_N%d.json" % (c, N))
    path = cm.gs_path(c, N)
    if path.exists():
        say("c=%d N=%d: converted file kept" % (c, N))
        return
    d = json.load(open(src))
    digits = max(len(v.split("e")[0].replace("-", "").replace(".", "").lstrip("0")) for v in d["xi"][:3])
    ctx.prec = int(digits / 0.30103) + 64
    eps_log2 = -float(arb(d["smallest_eigenvalue"]).log().mid()) / math.log(2)
    prec = 64 * (cm.needed_bits(eps_log2) // 64 + 1)
    ctx.prec = prec
    xi = [arb(v) for v in d["xi"]]
    nrm = (xi[0] * xi[0] + 2 * sum((v * v for v in xi[1:]), arb(0))).sqrt()
    if xi[0] < 0:
        nrm = -nrm
    xu = [arb((v / nrm).mid()) for v in xi]
    out = {
        "cutoff": c, "N": N, "prec_bits": prec,
        "L": cm.s_full(arb(c).log(), prec),
        "eps": cm.s_full(arb(d["smallest_eigenvalue"]), prec),
        "eps_rel_radius": (d.get("eigenvalue_radius") or 0.0),
        "xi_unit": [cm.s_full(v, prec) for v in xu],
        "xi_max_radius": d.get("xi_max_radius"),
        "sum_xi_unit": cm.s_full(xu[0] + 2 * sum(xu[1:], arb(0)), prec),
        "simple_even": bool(d.get("simple_even", True)),
        "seconds": d.get("seconds"),
        "source": str(src.relative_to(ROOT)), "source_prec_bits": d.get("prec_bits"), "source_digits": digits,
        "note": "unit-norm copy of the coordinator's file; prec_bits is the working precision for the zeros, "
                "only the %d digits of the source carry information" % digits,
    }
    path.write_text(json.dumps(out))
    say("c=%d N=%d: converted from %s (%d digits, computed at %s bits, vector radius %s); eps = %s; working precision for the zeros %d bits" % (
        c, N, out["source"], digits, d.get("prec_bits"), d.get("xi_max_radius"),
        d["smallest_eigenvalue"][:14] + d["smallest_eigenvalue"][d["smallest_eigenvalue"].find("e"):], prec))


def main():
    ec.RUNS.mkdir(parents=True, exist_ok=True)
    mode, jobs = sys.argv[1], sys.argv[2:]
    for a in jobs:
        v = [int(x) for x in a.split(":")]
        if mode == "run":
            run(v[0], v[1], v[2] if len(v) > 2 else 1024)
        elif mode == "convert":
            convert(v[0], v[1])


if __name__ == "__main__":
    main()
