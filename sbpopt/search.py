"""Nonlinear search over the free parameters of a restricted SBP closure family.

Every member of the restricted family satisfies the accuracy and SBP conditions by
construction (see :mod:`sbpopt.family`). The search picks the free parameters theta to

    minimize   E(theta)             leading boundary truncation constant
    subject to lambda_min(H0) >= delta   (SPD norm, hence energy stability under injection)
               cond(H0) <= kappa_max        (well-conditioned norm block)

in two phases per random start: (1) drive the constraint violation to zero,
(2) minimize E with exact penalties on both constraints. Every candidate is
then checked independently: SPD, SBP identity, boundary accuracy, energy identity, and
max Re(lambda) <= 0 on N + 1 = 31, 61, 91 points.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import factorial

import numpy as np
from scipy.optimize import minimize

from .family import Family
from .operators import Closure, accuracy_residuals, sbp_residual
from .stability import energy_identity_residual, is_spd, max_real_part


def truncation_constant(cl: Closure) -> float:
    """max_i |(H0^{-1}(Q0 x^{2p} - 2p H0 x^{2p-1}))_i| / (2p)! on the boundary rows."""
    p, r = cl.p, cl.r
    x = np.arange(1, r + p + 1, dtype=float)
    k = 2 * p
    e = cl.Q0 @ x**k - k * cl.H0 @ x[:r] ** (k - 1)
    return float(np.abs(np.linalg.solve(cl.H0, e)).max() / factorial(k))


def min_norm_eig(cl: Closure) -> float:
    """Smallest eigenvalue of the boundary norm block H0."""
    return float(np.linalg.eigvalsh(cl.H0).min())


@dataclass
class Candidate:
    """One optimized closure and its verification record."""

    theta: np.ndarray
    closure: Closure
    truncation: float
    lambda_min: float
    cond_H0: float
    max_re: float
    sbp_res: float
    acc_res: float
    energy_res: float

    @property
    def stable(self) -> bool:
        """SPD norm, exact SBP/energy identities, and no right-half-plane eigenvalue."""
        return (is_spd(self.closure.H0) and self.max_re <= 1e-10 and self.sbp_res < 1e-12
                and self.acc_res < 1e-8 and self.energy_res < 1e-9)


def verify(theta, cl: Closure) -> Candidate:
    """Run every independent check on a closure."""
    return Candidate(
        theta=np.asarray(theta, float), closure=cl, truncation=truncation_constant(cl),
        lambda_min=min_norm_eig(cl), cond_H0=float(np.linalg.cond(cl.H0)),
        max_re=max_real_part(cl), sbp_res=sbp_residual(cl),
        acc_res=float(accuracy_residuals(cl)[:2 * cl.p].max()),
        energy_res=energy_identity_residual(cl),
    )


def search(family: Family, starts: int = 40, delta: float = 0.1, kappa_max: float = 1e3,
           box: float = 3.0, seed: int = 1, maxiter: int = 8000) -> list[Candidate]:
    """Multi-start two-phase downhill-simplex search; returns verified candidates sorted by E."""
    rng = np.random.default_rng(seed)
    out = []

    def violation(cl):
        lam = np.linalg.eigvalsh(cl.H0)
        if lam[0] <= 0.0:
            return 10.0 - lam[0]
        return max(0.0, delta - lam[0]) + max(0.0, np.log10(lam[-1] / lam[0] / kappa_max))

    for _ in range(starts):
        th0 = rng.uniform(-box, box, family.n_free)
        feas = minimize(lambda th: violation(family.closure(th)), th0,
                        method="Nelder-Mead", options=dict(maxiter=4000, xatol=1e-8, fatol=1e-12))
        if feas.fun > 0.0:
            continue

        def objective(th):
            cl = family.closure(th)
            return truncation_constant(cl) + 1e3 * violation(cl)

        res = minimize(objective, feas.x, method="Nelder-Mead",
                       options=dict(maxiter=maxiter, xatol=1e-10, fatol=1e-13))
        out.append(verify(res.x, family.closure(res.x, "optimized")))
    return sorted(out, key=lambda c: c.truncation)


def write_closure(cl: Closure, stem) -> None:
    """Write ``<stem>_H.csv`` and ``<stem>_Q.csv`` in the same flat format as closures/."""
    np.savetxt(f"{stem}_H.csv", cl.H0.ravel(), fmt="%.17g")
    np.savetxt(f"{stem}_Q.csv", cl.Q0.ravel(), fmt="%.17g")
