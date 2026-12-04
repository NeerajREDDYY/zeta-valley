"""Experiment 16, step 0: windows of zeta zeros needed for the larger samples.

    PYTHONPATH=src .venv/bin/python experiments/exp16_zeros.py <first index> <count> [threads]

Computes zeros number first .. first+count-1 with python-flint (Arb, proven error bounds),
checks that every radius is far below float64 rounding, and caches them as
results/exp16/zeros_<first>_<count>.npy (float64 heights). Work is done in chunks so that a
partial file exists if the job is stopped.
"""

from __future__ import annotations

import sys
import time

import numpy as np

from zv import RESULTS

OUT = RESULTS / "exp16"


def path(first: int, count: int):
    return OUT / f"zeros_{first}_{count}.npy"


def load(first: int, count: int) -> np.ndarray:
    """Heights of the zeros number first .. first + count - 1 from the cache (a longer cached
    window with the same first zero is cut to size)."""
    if path(first, count).exists():
        return np.load(path(first, count))
    for p in sorted(OUT.glob(f"zeros_{first}_*.npy")):
        if p.name.endswith(".partial.npy"):
            continue
        if int(p.stem.split("_")[2]) >= count:
            return np.load(p)[:count]
    raise FileNotFoundError(f"no cached zeros for first = {first}, count = {count}; run exp16_zeros.py")


def main():
    import flint

    first, count = int(float(sys.argv[1])), int(sys.argv[2])
    threads = int(sys.argv[3]) if len(sys.argv) > 3 else 1
    OUT.mkdir(parents=True, exist_ok=True)
    flint.ctx.prec = 96
    flint.ctx.threads = threads
    part = OUT / f"zeros_{first}_{count}.partial.npy"
    out = np.full(count, np.nan)
    done = 0
    if part.exists():
        old = np.load(part)
        done = int(np.isfinite(old).sum())
        out[:done] = old[:done]
    t0 = time.time()
    chunk = 250
    while done < count:
        k = min(chunk, count - done)
        for i, z in enumerate(flint.acb.zeta_zeros(first + done, k)):
            im = z.imag
            if not float(im.rad()) < 1e-15 * max(1.0, float(im.mid())):
                raise RuntimeError("zero not computed to the requested precision")
            out[done + i] = float(im.mid())
        done += k
        np.save(part, out)
        print(f"{done}/{count} zeros, {time.time() - t0:.0f} s", flush=True)
    np.save(path(first, count), out)
    part.unlink()
    print("done", flush=True)


if __name__ == "__main__":
    main()
