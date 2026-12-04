"""Experiment 15, step 1: zeros of Dirichlet L-functions, with a completeness check in every block.

    PYTHONPATH=src .venv/bin/python experiments/exp15_zeros.py NAME Q L T_START T_END [processes]

NAME is the name of the cache file results/exp15/zeros/NAME.npz; chi_Q(L, .) is the character in
Conrey's numbering (python-flint). The zeros are the sign changes of Arb's Hardy function, refined by
Brent's method to about 2e-12. In every block of about 80 zeros the number of sign changes is compared
with N(T_b) - N(T_a), where N(T) = theta(T)/pi + S(T) is computed exactly (S(T) from the continuous
argument of L(sigma + iT), sigma from 12 down to 1/2); if zeros are missing the block is refined.
"""

from __future__ import annotations

import json
import sys
import time

import numpy as np

from zv import RESULTS, lfun

OUT = RESULTS / "exp15" / "zeros"


def main():
    name, q, l, t1, t2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
    procs = int(sys.argv[6]) if len(sys.argv) > 6 else 4
    OUT.mkdir(parents=True, exist_ok=True)
    path = OUT / f"{name}.npz"
    if path.exists():
        print(f"{name}: cache exists, nothing to do")
        return
    chi = lfun.DirichletL(q, l, name=name)
    print(f"{name}: chi_{q}({l},.) order {chi.order}, parity a = {chi.a}, real {chi.is_real}, "
          f"root number {chi.root_number:.6f} (arg {chi.arg_eps:+.6f}); zeros in ({t1}, {t2}]", flush=True)
    t0 = time.time()
    r = lfun.find_zeros(chi, t1, t2, processes=procs, log=lambda s: print(s, flush=True))
    z = r["zeros"]
    idx = r["first_index"] + np.arange(len(z))
    # offset of the smooth count at the zeros (F6.19): mean of theta(gamma_n)/pi - (n - 1/2)
    off = chi.smooth(z) - (idx - 0.5)
    info = {k: v for k, v in r.items() if k != "zeros"}
    info.update({"name": name, "q": q, "l": l, "order": chi.order, "parity": chi.a, "arg_root_number": chi.arg_eps,
                 "seconds": time.time() - t0, "mean_offset": float(off.mean()), "max_abs_offset": float(np.abs(off).max()),
                 "min_gap_in_mean_gaps": float(np.min(np.diff(z) * chi.density(z[1:]))) if len(z) > 1 else None})
    print(f"  found {r['found_total']} zeros, expected {r['expected_total']}; blocks {r['blocks']}, refined {r['blocks_refined']}, "
          f"mismatched {len(r['mismatched_blocks'])}; mean offset {info['mean_offset']:+.5f}, max |S| at zeros {info['max_abs_offset']:.3f}; "
          f"smallest gap {info['min_gap_in_mean_gaps']:.4f} mean gaps; {info['seconds']:.0f} s", flush=True)
    np.savez(path, zeros=z, index=idx, info=json.dumps(info))
    (OUT / f"{name}.json").write_text(json.dumps(info, indent=1))


if __name__ == "__main__":
    main()
