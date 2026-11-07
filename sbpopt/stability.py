"""Eigenvalue and energy stability of SBP closures with injected boundary data.

Model problem: u_t + u_x = 0 on [0, 1], inflow u(0, t) = g(t). Injection removes the
boundary unknown u_0 and evolves the remaining N values with

    d u~/dt = -D~ u~ + BC,

where ``~`` deletes the first row and column. The semi-discretization is stable when
every eigenvalue of -D~ satisfies Re(lambda) <= 0. With a restricted norm
(H0[0, j] = 0 for j > 0) one has H~ D~ = Q~ and

    d/dt ||u~||^2_{H~} = -u_N^2 <= 0,

so energy stability holds for every SPD restricted closure; full-norm closures carry
no such guarantee.
"""
from __future__ import annotations

import numpy as np
from scipy.linalg import expm

from .operators import Closure, assemble, derivative


def injection_operator(cl: Closure, n: int) -> np.ndarray:
    """-D~ on n points spanning [0, 1] (spacing 1/(n-1)), boundary row and column removed."""
    D = derivative(cl, n, 1.0 / (n - 1))
    return -D[1:, 1:]


def injection_spectrum(cl: Closure, n: int) -> np.ndarray:
    """Eigenvalues of the injected advection operator."""
    return np.linalg.eigvals(injection_operator(cl, n))


def max_real_part(cl: Closure, sizes=(31, 61, 91)) -> float:
    """Largest Re(lambda) over the grids used for the eigenvalue test."""
    return float(max(injection_spectrum(cl, n).real.max() for n in sizes))


def spectral_radius(cl: Closure, n: int = 61) -> float:
    """dx * max |lambda| of the injected operator (sets the explicit time-step limit)."""
    return float(np.abs(injection_spectrum(cl, n)).max() / (n - 1))


def energy_identity_residual(cl: Closure, n: int = 61) -> float:
    """max |H~ D~ + (H~ D~)^T - e_N e_N^T| in unit spacing; zero for restricted norms."""
    H, Q = assemble(cl, n)
    D = np.linalg.solve(H, Q)
    M = H[1:, 1:] @ D[1:, 1:]
    E = np.zeros_like(M)
    E[-1, -1] = 1.0
    return float(np.abs(M + M.T - E).max())


def is_spd(H0: np.ndarray) -> bool:
    """Symmetric positive definite test via Cholesky."""
    if not np.allclose(H0, H0.T):
        return False
    try:
        np.linalg.cholesky(H0)
        return True
    except np.linalg.LinAlgError:
        return False


def energy_history(cl: Closure, n: int, times: np.ndarray, seed: int = 0) -> np.ndarray:
    """Discrete energy ||u~(t)||_{H~} / ||u~(0)||_{H~} for zero inflow data.

    A random initial state excites every eigenmode, so any right-half-plane
    eigenvalue shows up as exponential growth of the energy.
    """
    A = injection_operator(cl, n)
    H, _ = assemble(cl, n)
    Ht = H[1:, 1:]
    u0 = np.random.default_rng(seed).standard_normal(A.shape[0])
    norm = lambda u: np.sqrt(u @ Ht @ u)
    dt = times[1] - times[0]
    step = expm(dt * A)
    out, u = [], u0.copy()
    for _ in times:
        out.append(norm(u) / norm(u0))
        u = step @ u
    return np.array(out)
