"""Artificial level lists that share the average density of the zeta zeros.

Each list is made by choosing "unfolded" positions xi_1 < xi_2 < ... with
mean spacing 1, then solving  smooth_count(t_n) = xi_n  for the heights t_n.

  gue        eigenvalues of a large random Hermitian matrix (local statistics
             like the zeros, but without the arithmetic)
  poisson    independent random positions (no level repulsion)
  picket     perfectly regular positions xi_n = n - 1/2 (no fluctuation)
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh_tridiagonal

from .primesum import smooth_count


def heights_from_unfolded(xi: np.ndarray) -> np.ndarray:
    """Solve theta(t)/pi + 1 = xi for t (Newton iteration)."""
    xi = np.asarray(xi, dtype=float)
    t = 2 * np.pi * np.maximum(xi, 2.0) / np.log(np.maximum(xi, 3.0)) + 10.0
    for _ in range(80):
        t = t - (smooth_count(t) - xi) / (np.log(t / (2 * np.pi)) / (2 * np.pi))
        t = np.maximum(t, 9.7)
    return t


def gue_unfolded(n: int, seed: int = 0) -> np.ndarray:
    """n consecutive unfolded GUE eigenvalues from the middle of the spectrum.

    Uses the tridiagonal model of Dumitriu & Edelman (2002) with beta = 2 and a
    matrix three times larger than n, unfolded with the semicircle law.
    """
    rng = np.random.default_rng(seed)
    m = 3 * n
    diag = rng.normal(size=m)
    off = np.sqrt(rng.chisquare(2 * np.arange(m - 1, 0, -1)) / 2.0)
    lam = eigh_tridiagonal(diag, off, eigvals_only=True) / (2.0 * np.sqrt(m))  # semicircle on [-1, 1]
    lam = np.clip(lam, -1.0, 1.0)
    cdf = 0.5 + (lam * np.sqrt(1 - lam**2) + np.arcsin(lam)) / np.pi
    xi = m * cdf
    mid = xi[m // 2 - n // 2 : m // 2 - n // 2 + n]
    return mid - mid[0] + 0.5 + (mid[0] - np.floor(mid[0]))


def poisson_unfolded(n: int, seed: int = 0) -> np.ndarray:
    rng = np.random.default_rng(seed)
    return np.cumsum(rng.exponential(size=n))


def surrogate_levels(kind: str, n: int, seed: int = 0) -> np.ndarray:
    if kind == "gue":
        xi = gue_unfolded(n, seed)
    elif kind == "poisson":
        xi = poisson_unfolded(n, seed)
    elif kind == "picket":
        xi = np.arange(1, n + 1) - 0.5
    else:
        raise ValueError(kind)
    # keep the first level near the first zero so the valleys are comparable
    xi = xi - xi[0] + 0.5
    return heights_from_unfolded(xi)
