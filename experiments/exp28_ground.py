"""Experiment 28, step 1: the ground state of the truncated Weil matrix at high precision.

    PYTHONPATH=src ./.venv/bin/python experiments/exp28_ground.py 13:240:1024 ...
    (cutoff:N:precision bits; a fourth field "t" stores the file with the precision in its name,
     for the double-precision check)

One job after the other (memory rule of the project: this helper may use 1.5 GB in total).
Each job writes results/exp28/runs/gs_c<c>_N<N>.json and prints its time and its peak memory.
"""
from __future__ import annotations

import sys
import time

import exp28_common as cm


def main():
    for a in sys.argv[1:]:
        v = a.split(":")
        c, N, prec = int(v[0]), int(v[1]), int(v[2])
        tag = len(v) > 3 and v[3] == "t"
        t0 = time.time()
        d = cm.compute_ground(c, N, prec, tag_prec=tag)
        print("c=%d N=%d prec=%d: eps=%s rel.radius=%.1e  xi radius=%.1e  %.0f s (this call %.0f s)  peak memory %.2f GB" % (
            c, N, prec, d["eps"][:22] + d["eps"][d["eps"].find("e"):], d["eps_rel_radius"], d["xi_max_radius"],
            d["seconds"], time.time() - t0, cm.peak_gb()), flush=True)


if __name__ == "__main__":
    main()
