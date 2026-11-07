"""Assembly of first-derivative summation-by-parts operators D1 = H^{-1} Q.

A closure of order SBP(2p, 2p-1) is stored as two boundary blocks:

* ``H0`` (r x r): the norm (quadrature) block at the left wall,
* ``Q0`` (r x (r+p)): the left-wall rows of the difference operator.

The right wall is the mirror image, H_NN = A H0 A and Q_NN = -A Q0 A with A the
anti-diagonal identity, and the interior uses the central 2p-order stencil.
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from pathlib import Path

import numpy as np

CLOSURE_DIR = Path(__file__).resolve().parents[1] / "closures"

# Central first-derivative stencil coefficients a_1..a_p of order 2p.
INTERIOR = {
    2: [Fraction(2, 3), Fraction(-1, 12)],
    3: [Fraction(3, 4), Fraction(-3, 20), Fraction(1, 60)],
    4: [Fraction(4, 5), Fraction(-1, 5), Fraction(4, 105), Fraction(-1, 280)],
}

# name -> (p, r, norm form)
CATALOG = {
    "sbp43_full": (2, 4, "full"),
    "sbp43_restricted": (2, 5, "restricted"),
    "sbp65_full": (3, 6, "full"),
    "sbp65_restricted": (3, 7, "restricted"),
    "sbp87_full": (4, 8, "full"),
    "sbp43_restricted_optimized": (2, 5, "restricted"),
    "sbp65_restricted_optimized": (3, 7, "restricted"),
}


@dataclass
class Closure:
    """Boundary blocks of one SBP(2p, 2p-1) closure."""

    name: str
    p: int
    H0: np.ndarray
    Q0: np.ndarray
    form: str = "restricted"

    @property
    def r(self) -> int:
        """Number of modified boundary rows."""
        return self.H0.shape[0]

    @property
    def label(self) -> str:
        return f"SBP({2 * self.p},{2 * self.p - 1}) {self.form}"


def load_closure(name: str, directory: Path | str = CLOSURE_DIR) -> Closure:
    """Read ``<name>_H.csv`` and ``<name>_Q.csv`` (row-major, one value per line)."""
    p, r, form = CATALOG[name]
    d = Path(directory)
    H0 = np.loadtxt(d / f"{name}_H.csv").reshape(r, r)
    Q0 = np.loadtxt(d / f"{name}_Q.csv").reshape(r, r + p)
    return Closure(name, p, H0, Q0, form)


def assemble(cl: Closure, n: int) -> tuple[np.ndarray, np.ndarray]:
    """Return dense (H, Q) on ``n`` grid points with unit spacing."""
    p, r = cl.p, cl.r
    if n < 2 * r + p:
        raise ValueError(f"need at least {2 * r + p} points, got {n}")
    H = np.eye(n)
    H[:r, :r] = cl.H0
    H[-r:, -r:] = cl.H0[::-1, ::-1]
    Q = np.zeros((n, n))
    a = np.array([float(c) for c in INTERIOR[p]])
    for i in range(r, n - r):
        Q[i, i + 1:i + p + 1] = a
        Q[i, i - p:i][::-1] = -a
    Q[:r, :r + p] = cl.Q0
    Q[-r:, -(r + p):] = -cl.Q0[::-1, ::-1]
    return H, Q


def derivative(cl: Closure, n: int, dx: float = 1.0) -> np.ndarray:
    """Dense first-derivative matrix D1 = H^{-1} Q / dx."""
    H, Q = assemble(cl, n)
    return np.linalg.solve(H, Q) / dx


def sbp_residual(cl: Closure, n: int = 64) -> float:
    """max |Q + Q^T - B| with B = diag(-1, 0, ..., 0, 1)."""
    _, Q = assemble(cl, n)
    B = np.zeros((n, n))
    B[0, 0], B[-1, -1] = -1.0, 1.0
    return float(np.abs(Q + Q.T - B).max())


def accuracy_residuals(cl: Closure, n: int = 64) -> np.ndarray:
    """max_i |(D1 x^k)_i - k x_i^(k-1)| for k = 0..2p, on x in [0, 1]."""
    x = np.linspace(0.0, 1.0, n)
    D = derivative(cl, n, x[1] - x[0])
    out = []
    for k in range(2 * cl.p + 1):
        exact = k * x ** (k - 1) if k > 0 else np.zeros(n)
        out.append(np.abs(D @ x**k - exact).max())
    return np.array(out)


def convergence(cl: Closure, sizes=(100, 150, 200, 250, 300, 350, 400)) -> tuple[np.ndarray, np.ndarray]:
    """L-infinity error of D1 applied to exp(sin 8x + cos 8x) on a periodic-free grid."""
    errs = []
    for n in sizes:
        x = np.linspace(0.0, 1.0, n)
        D = derivative(cl, n, x[1] - x[0])
        f = np.exp(np.sin(8 * x) + np.cos(8 * x))
        df = 8 * f * (np.cos(8 * x) - np.sin(8 * x))
        errs.append(np.abs(D @ f - df).max())
    return np.array(sizes), np.array(errs)


def observed_order(sizes: np.ndarray, errs: np.ndarray) -> float:
    """Least-squares slope of log(err) against log(1/(n-1)) over the last three grids."""
    h = 1.0 / (np.asarray(sizes, float) - 1)
    return float(np.polyfit(np.log(h[-3:]), np.log(errs[-3:]), 1)[0])
