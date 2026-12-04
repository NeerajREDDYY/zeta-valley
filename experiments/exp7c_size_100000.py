"""Experiment 7c: the checks of experiment 7b repeated with the 100,000-level potentials included.

The potentials valley_zeros_100000_0.npz and valley_gue_100000_1.npz were finished after
experiment 7b was written up. This script runs the same four analysis scripts again (they pick up
every stored potential) but writes to results/exp7c, so the outputs of experiment 7b that the
valley paper cites stay untouched.

    PYTHONPATH=src:experiments NUMBA_NUM_THREADS=8 OMP_NUM_THREADS=8 .venv/bin/python experiments/exp7c_size_100000.py
"""

from __future__ import annotations

import shutil
import sys
import time

import exp7b_common as C
from zv import RESULTS

OUT = RESULTS / "exp7c"


def main():
    (OUT / "first_order").mkdir(parents=True, exist_ok=True)
    for f in (RESULTS / "exp7b" / "first_order").glob("*.npy"):  # reuse the stored first-order sums
        if not (OUT / "first_order" / f.name).exists():
            shutil.copy(f, OUT / "first_order" / f.name)
    C.OUT7B = OUT
    import exp7b_drift
    import exp7b_first_order
    import exp7b_roughness
    import exp7b_spectrum

    which = sys.argv[1:] or ["first_order", "drift", "spectrum", "roughness"]
    for name in which:
        t0 = time.time()
        print(f"===== {name}", flush=True)
        {"drift": exp7b_drift, "first_order": exp7b_first_order, "roughness": exp7b_roughness, "spectrum": exp7b_spectrum}[name].main()
        print(f"===== {name} done in {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    main()
