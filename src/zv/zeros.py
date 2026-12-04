"""Heights of the nontrivial zeros of the Riemann zeta function.

The zeros are computed with python-flint (FLINT/Arb), which returns each height
together with a proven error bound. They are cached as plain text in data/.
"""

from __future__ import annotations

import numpy as np

from . import DATA

DIGITS = 30  # decimal digits stored in the text file


def compute_zeros(n: int, prec_bits: int = 160) -> list[str]:
    """First n zero heights as decimal strings, each correct to DIGITS digits."""
    import flint

    old = flint.ctx.prec
    flint.ctx.prec = prec_bits
    try:
        out = []
        for z in flint.acb.zeta_zeros(1, n):
            im = z.imag
            # The proven radius must be far below the last stored digit.
            if not float(im.rad()) < 10.0 ** (-(DIGITS + 2)):
                raise RuntimeError("zero not computed to the requested precision")
            out.append(im.mid().str(DIGITS + 6, radius=False))
        return out
    finally:
        flint.ctx.prec = old


def zeros_file(n: int):
    return DATA / f"zeros_{n}.txt"


def load_zeros(n: int) -> np.ndarray:
    """First n zero heights as float64. Computes and caches them if needed."""
    path = zeros_file(n)
    if not path.exists():
        DATA.mkdir(parents=True, exist_ok=True)
        rows = compute_zeros(n)
        header = (
            f"# First {n} nontrivial zeros of the Riemann zeta function (imaginary parts).\n"
            "# Computed with python-flint (FLINT/Arb), proven error below 1e-30.\n"
            "# Columns: index, height\n"
        )
        path.write_text(header + "".join(f"{i + 1} {s}\n" for i, s in enumerate(rows)))
    data = np.loadtxt(path, usecols=1)
    if len(data) != n:
        raise RuntimeError(f"{path} has {len(data)} rows, expected {n}")
    return data


def load_zeros_float(n: int, threads: int = 4) -> np.ndarray:
    """First n zero heights as float64, for large n. Cached as data/zeros_float_<n>.npy.

    Each height is computed with a proven error far below float64 rounding.
    """
    path = DATA / f"zeros_float_{n}.npy"
    if path.exists():
        return np.load(path)
    import flint

    old_prec, old_threads = flint.ctx.prec, flint.ctx.threads
    flint.ctx.prec = 96
    flint.ctx.threads = threads
    try:
        out = np.empty(n)
        chunk = 5000
        for start in range(0, n, chunk):
            count = min(chunk, n - start)
            for i, z in enumerate(flint.acb.zeta_zeros(start + 1, count)):
                im = z.imag
                if not float(im.rad()) < 1e-18:
                    raise RuntimeError("zero not computed to the requested precision")
                out[start + i] = float(im.mid())
    finally:
        flint.ctx.prec, flint.ctx.threads = old_prec, old_threads
    DATA.mkdir(parents=True, exist_ok=True)
    np.save(path, out)
    return out
