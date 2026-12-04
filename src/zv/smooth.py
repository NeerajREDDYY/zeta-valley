"""The smooth Wu-Sprung valley.

Units: the Schroedinger equation is  -psi'' + V(x) psi = E psi  and the energy
levels E_n are the zero heights themselves (E = gamma, not gamma squared).

The smooth count of zeros below height E is

    N(E) = (E / 2 pi) ln(E / (2 pi e)) + 7/8 .

For a symmetric valley the semiclassical (WKB) count of levels below E is
(2/pi) * integral_0^{x(E)} sqrt(E - V) dx. Setting the two equal and solving
the resulting Abel integral equation gives the valley in the implicit form
x(V) below (Wu & Sprung 1993, eq. 7, as quoted by Slater 2007 and by
Schumayer, van Zyl & Hutchinson 2008).
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import brentq

# Bottom of the valley used in the literature (Wu & Sprung): V0 = 3.10073 * pi.
V0_LITERATURE = 3.10073 * np.pi


def smooth_count(E):
    """Smooth number of zeros with height below E (Riemann-von Mangoldt main terms)."""
    E = np.asarray(E, dtype=float)
    return E / (2 * np.pi) * np.log(E / (2 * np.pi * np.e)) + 7.0 / 8.0


def v0_exact_root() -> float:
    """The exact solution of N(V0) = 0 above 2*pi (about 3.0803*pi).

    The literature value 3.10073*pi gives N(V0) = 0.0045, not exactly 0.
    """
    return brentq(lambda e: float(smooth_count(e)), 2 * np.pi + 1e-9, 20.0, xtol=1e-15)


def x_of_V(V, V0: float = V0_LITERATURE):
    """Half-width x of the smooth valley at energy V (for V >= V0)."""
    V = np.asarray(V, dtype=float)
    a = np.sqrt(np.maximum(V - V0, 0.0))
    s = np.sqrt(V)
    with np.errstate(divide="ignore", invalid="ignore"):
        log_term = np.where(a > 0, s * np.log((s + a) / (s - a)), 0.0)
    return (a * np.log(V0 / (2 * np.pi * np.e**2)) + log_term) / np.pi


def V_of_x(x, V0: float = V0_LITERATURE):
    """Smooth valley V(x), even in x, found by inverting x(V) point by point."""
    x = np.abs(np.atleast_1d(np.asarray(x, dtype=float)))
    out = np.empty_like(x)
    for i, xi in enumerate(x):
        if xi == 0.0:
            out[i] = V0
            continue
        hi = V0 + 1.0
        while x_of_V(hi, V0) < xi:
            hi = V0 + 2.0 * (hi - V0)
        out[i] = brentq(lambda v: float(x_of_V(v, V0)) - xi, V0, hi, xtol=1e-13, rtol=1e-15)
    return out


def V_of_x_fast(x, V0: float = V0_LITERATURE, nodes: int = 400_000):
    """Smooth valley on many points at once (spline through a dense table of x(V)).

    Agrees with V_of_x to about 1e-9; use it for grids with millions of points.
    """
    from scipy.interpolate import CubicSpline

    x = np.abs(np.asarray(x, dtype=float))
    x_max = float(x.max()) * 1.001 + 1e-6
    hi = V0 + 1.0
    while x_of_V(hi, V0) < x_max:
        hi = V0 + 2.0 * (hi - V0)
    a = np.linspace(0.0, np.sqrt(hi - V0), nodes)  # V - V0 = a^2 makes V(x) smooth at the bottom
    table_V = V0 + a * a
    table_x = x_of_V(table_V, V0)
    return CubicSpline(table_x, table_V)(x)
