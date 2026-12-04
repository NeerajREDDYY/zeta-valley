"""Method A: least-squares fit of a valley to a list of target levels.

This follows the idea of Wu & Sprung (1993): start from the smooth valley and
change it until its lowest N levels sit on the targets. The sensitivity of a
level to the valley is its squared wavefunction, dE_k / dV(x) = psi_k(x)^2.

Wu & Sprung minimised the sum of squared level errors with conjugate
gradients. Here each step is a Gauss-Newton step: the smallest change of the
valley that removes the current level errors to first order. "Smallest" needs
a measure of size, and two are offered:

  smooth_length=None   smallest change in the plain least-squares sense
                       (integral of dV^2). The valley is left untouched where
                       the fitted states do not reach.
  smooth_length=ell    smoothest change: minimise the integral of
                       dV'^2 + (dV / ell)^2.

A finite list of levels does not fix a valley uniquely, so the two choices
give two different valleys with the same first N levels.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solveh_banded

from .solver import Solver


def _apply_inverse_metric(D: np.ndarray, dx: float, ell: float) -> np.ndarray:
    """Return W^{-1} D^T for W = -d^2/dx^2 + 1/ell^2 (even at x = 0, free at the far end)."""
    n = D.shape[1]
    diag = np.full(n, 2.0 / dx**2 + 1.0 / ell**2)
    diag[0] = 1.0 / dx**2 + 1.0 / ell**2  # mirror point: V(-x) = V(x)
    diag[-1] = 1.0 / dx**2 + 1.0 / ell**2
    off = np.full(n, -1.0 / dx**2)
    off[0] = 0.0
    return solveh_banded(np.vstack([off, diag]), D.T, lower=False)


def fit_valley(
    solver: Solver,
    V_start: np.ndarray,
    targets: np.ndarray,
    tol: float = 1e-10,
    max_iter: int = 80,
    smooth_length: float | None = None,
    verbose: bool = True,
):
    """Return (V, history). history is a list of max |level error| per iteration."""
    V = V_start.copy()
    N = len(targets)
    history = []
    for it in range(max_iter):
        E, D = solver.levels(V, N, vectors=True)
        r = targets - E
        err = float(np.max(np.abs(r)))
        history.append(err)
        if verbose:
            print(f"  fit iteration {it:2d}: max level error {err:.3e}", flush=True)
        if err < tol:
            break
        if smooth_length is None:
            WD = D.T
        else:
            WD = _apply_inverse_metric(D, solver.dx, smooth_length)
        G = D @ WD
        try:
            coef = np.linalg.solve(G, r)
        except np.linalg.LinAlgError:
            coef = np.linalg.lstsq(G, r, rcond=None)[0]
        dV = WD @ coef
        # Backtrack if the step makes things worse (far from the solution).
        step = 1.0
        while step > 1e-3:
            E_try = solver.levels(V + step * dV, N)
            if np.max(np.abs(targets - E_try)) < err:
                break
            step *= 0.5
        V = V + step * dV
    return V, history
