"""Roughness estimators, second version (the window-width bias of zv.fractal.oscillation is fixed).

What was wrong in zv.fractal.oscillation: a sliding window of w grid points covers w - 1 grid
steps, but the result was assigned to the scale w steps. At the smallest windows the scale was
wrong by up to a factor 2 (w = 2), which lowered the log-log slope: a smooth curve came out with
"dimension" 0.7, which is impossible for a curve (the minimum is 1).

Here the box-type (oscillation) estimator is defined by the span, exactly like the madogram lag:

    oscillation(y, spans)[i] = mean over x of ( max - min of y on [x, x + span * dx] )

so a window holds span + 1 grid points and is assigned the scale span * dx. For a smooth curve
both estimators grow like the scale (slope 1, dimension 1); for a curve of dimension D like
scale^(2 - D).

zv.fractal is left unchanged so that the stored numbers of experiment 7 can be reproduced.
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import maximum_filter1d, minimum_filter1d

from .fractal import fitted_dimension, fractional_noise_curve, local_dimension, madogram  # noqa: F401  (unchanged parts)


def oscillation(y: np.ndarray, spans_in_steps) -> np.ndarray:
    """Mean of (max - min) of y over all windows that span the given number of grid steps."""
    y = np.asarray(y, dtype=float)
    out = []
    for s in spans_in_steps:
        s = int(s)
        if s < 1:
            raise ValueError("span must be at least one grid step")
        w = s + 1  # points in the window
        hi = maximum_filter1d(y, size=w, mode="nearest")
        lo = minimum_filter1d(y, size=w, mode="nearest")
        core = slice(w, len(y) - w) if len(y) > 3 * w else slice(None)
        out.append(float(np.mean((hi - lo)[core])))
    return np.array(out)


def fitted_dimension_points(scales, values, lo, hi):
    """Like fitted_dimension, and also returns the number of points used in the fit."""
    s, v = np.asarray(scales, float), np.asarray(values, float)
    sel = (s >= lo) & (s <= hi)
    return float(2.0 - np.polyfit(np.log(s[sel]), np.log(v[sel]), 1)[0]), int(sel.sum())


def sliding_dimension(scales, values, half_width: float = 0.5, n_out: int = 80):
    """Local dimension against scale: straight-line fits in windows of +- half_width in ln(scale)."""
    ln_s, ln_v = np.log(np.asarray(scales, float)), np.log(np.asarray(values, float))
    mid = np.geomspace(np.exp(ln_s[0]) * 1.3, np.exp(ln_s[-1]) / 1.3, n_out)
    D = np.full(n_out, np.nan)
    for i, c in enumerate(np.log(mid)):
        sel = np.abs(ln_s - c) <= half_width
        if sel.sum() >= 3:
            D[i] = 2.0 - np.polyfit(ln_s[sel], ln_v[sel], 1)[0]
    return mid, D
