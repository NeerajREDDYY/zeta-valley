"""Energy levels of a symmetric valley:  -psi'' + V(x) psi = E psi.

Method: sinc discrete-variable representation (Colbert & Miller 1992) on the
uniform grid x_i = (i - 1/2) dx, i = 1..n, together with its mirror image.
Because V is even, states are either even or odd, and the problem splits into
two matrices of size n. The method converges exponentially fast once the grid
resolves the shortest wavelength (it needs pi/dx well above sqrt(E - V)).

Level numbering: level 1 is the ground state. Odd-numbered levels are even
functions of x, even-numbered levels are odd functions of x.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import eigh


def grid(n: int, dx: float) -> np.ndarray:
    """Grid points on the positive half line."""
    return (np.arange(1, n + 1) - 0.5) * dx


def _kinetic_blocks(n: int, dx: float):
    i = np.arange(1, n + 1)
    d = i[:, None] - i[None, :]  # index distance between x_i and x_j
    s = i[:, None] + i[None, :] - 1  # index distance between x_i and -x_j
    with np.errstate(divide="ignore"):
        t_same = np.where(d == 0, np.pi**2 / 3.0, 2.0 * (-1.0) ** d / d.astype(float) ** 2)
    t_mirror = 2.0 * (-1.0) ** s / s.astype(float) ** 2
    even = (t_same + t_mirror) / dx**2
    odd = (t_same - t_mirror) / dx**2
    return even, odd


class Solver:
    """Reusable solver for a fixed grid (the kinetic matrices are built once)."""

    def __init__(self, n: int, dx: float):
        self.n = n
        self.dx = dx
        self.x = grid(n, dx)
        self._even, self._odd = _kinetic_blocks(n, dx)

    def levels(self, V: np.ndarray, nlev: int, vectors: bool = False):
        """Lowest nlev levels of the valley with values V on the grid.

        Returns E (ascending). With vectors=True also returns D, where
        D[k, i] = dE_k / dV_i (the squared wavefunction of level k at x_i).
        """
        n_even = (nlev + 1) // 2
        n_odd = nlev // 2
        E = np.empty(nlev)
        D = np.empty((nlev, self.n)) if vectors else None
        for block, count, start in ((self._even, n_even, 0), (self._odd, n_odd, 1)):
            if count == 0:
                continue
            H = block.copy()
            H[np.diag_indices(self.n)] += V
            if vectors:
                w, c = eigh(H, subset_by_index=(0, count - 1), overwrite_a=True, check_finite=False)
                D[start::2] = (c**2).T
            else:
                w = eigh(
                    H, eigvals_only=True, subset_by_index=(0, count - 1), overwrite_a=True, check_finite=False
                )
            E[start::2] = w
        # For an even valley the two parities interlace, so E is already sorted.
        return (E, D) if vectors else E
