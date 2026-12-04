"""Roughness ("fractal dimension") of a curve y(x) sampled on a uniform grid.

A valley built from finitely many levels is a smooth curve, so it has no true
fractal dimension. What can be measured is an effective dimension over a
range of scales, and the answer depends on that range. Two estimators are
used, both of the form  D = 2 - slope  of a log-log plot:

  oscillation (variation) method   the box-counting method for graphs in the
      form of Dubuc et al. (1989): the average over x of (max - min of y in a
      window of width s). It does not depend on how the y axis is scaled.
  madogram   half the mean absolute increment |y(x + s) - y(x)|, recommended
      over box counting by Gneiting, Sevcikova & Percival (2012).

For a curve of dimension D both quantities grow like s^(2 - D).
"""

from __future__ import annotations

import numpy as np
from scipy.ndimage import maximum_filter1d, minimum_filter1d


def oscillation(y: np.ndarray, widths_in_points) -> np.ndarray:
    """Mean of (max - min) of y over sliding windows of the given widths (in grid points)."""
    out = []
    for w in widths_in_points:
        w = int(w)
        hi = maximum_filter1d(y, size=w, mode="nearest")
        lo = minimum_filter1d(y, size=w, mode="nearest")
        core = slice(w, len(y) - w) if len(y) > 3 * w else slice(None)
        out.append(float(np.mean((hi - lo)[core])))
    return np.array(out)


def madogram(y: np.ndarray, lags_in_points) -> np.ndarray:
    """Half the mean absolute increment of y at the given lags (in grid points)."""
    return np.array([0.5 * float(np.mean(np.abs(y[int(l):] - y[: -int(l)]))) for l in lags_in_points])


def local_dimension(scales, values):
    """Effective dimension between neighbouring scales: 2 - d ln(value) / d ln(scale)."""
    s, v = np.log(np.asarray(scales, float)), np.log(np.asarray(values, float))
    return 2.0 - np.diff(v) / np.diff(s), np.exp(0.5 * (s[1:] + s[:-1]))


def fitted_dimension(scales, values, lo, hi):
    """Effective dimension from a straight-line fit over lo <= scale <= hi."""
    s, v = np.asarray(scales, float), np.asarray(values, float)
    sel = (s >= lo) & (s <= hi)
    slope = np.polyfit(np.log(s[sel]), np.log(v[sel]), 1)[0]
    return 2.0 - slope


def fractional_noise_curve(n: int, hurst: float, seed: int = 0) -> np.ndarray:
    """Test curve of known dimension D = 2 - hurst (spectral synthesis of fractional Brownian motion)."""
    rng = np.random.default_rng(seed)
    freqs = np.fft.rfftfreq(2 * n)
    amp = np.zeros_like(freqs)
    amp[1:] = freqs[1:] ** (-(hurst + 0.5))
    spec = amp * (rng.normal(size=len(freqs)) + 1j * rng.normal(size=len(freqs)))
    return np.fft.irfft(spec)[:n]
