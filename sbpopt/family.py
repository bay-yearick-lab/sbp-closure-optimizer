"""Exact parameterization of SBP(2p, 2p-1) boundary closures by free parameters.

The accuracy conditions D1 x^k = k x^(k-1), k = 0..2p-1, on the r boundary rows read

    Q0 x^k = k H0 x^(k-1),

which is linear jointly in the unknown entries of Q0 (skew-symmetric part of the
r x r block, with Q0[0,0] = -1/2 and the interior stencil fixed in columns r..r+p-1)
and of the symmetric norm block H0. Solving this system in exact rational arithmetic
gives every closure as

    z(theta) = z_0 + N theta,

with N a basis of the null space. The restricted norm (H0[0, j] = 0 for j > 0) is the
form that makes the injection boundary treatment energy-stable for every SPD member.
The symbolic Wolfram and Maxima scripts in ``symbolic/`` solve the same conditions in
Cholesky variables H0 = L L^T; this module is the linear, dependency-light route used
by the optimizer and the tests.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from fractions import Fraction

import numpy as np
from sympy import QQ
from sympy.polys.matrices import DomainMatrix

from .operators import INTERIOR, Closure


@dataclass
class Family:
    """Affine family of closures z = z0 + N theta for one (p, r, form)."""

    p: int
    r: int
    form: str
    unknowns: list = field(repr=False)
    A: np.ndarray = field(repr=False)
    b: np.ndarray = field(repr=False)
    z0: np.ndarray = field(repr=False)
    N: np.ndarray = field(repr=False)

    @property
    def n_free(self) -> int:
        """Number of free parameters left after the accuracy conditions."""
        return self.N.shape[1]

    def blocks(self, z: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Map an unknown vector to the boundary blocks (H0, Q0)."""
        p, r = self.p, self.r
        H0 = np.zeros((r, r))
        Q0 = np.zeros((r, r + p))
        Q0[0, 0] = -0.5
        a = [float(c) for c in INTERIOR[p]]
        for i in range(r):
            for j in range(r, r + p):
                if i >= p and j - i <= p:
                    Q0[i, j] = a[j - i - 1]
        for val, (kind, i, j) in zip(z, self.unknowns):
            if kind == "q":
                Q0[i, j], Q0[j, i] = val, -val
            else:
                H0[i, j] = H0[j, i] = val
        return H0, Q0

    def closure(self, theta, name: str = "candidate") -> Closure:
        """Closure for free-parameter vector ``theta``."""
        z = self.z0 + self.N @ np.asarray(theta, float)
        H0, Q0 = self.blocks(z)
        return Closure(name, self.p, H0, Q0, self.form)

    def coordinates(self, cl: Closure) -> tuple[np.ndarray, float]:
        """Least-squares free parameters of an existing closure and the fit residual."""
        z = np.array([cl.Q0[i, j] if k == "q" else cl.H0[i, j] for k, i, j in self.unknowns])
        theta, *_ = np.linalg.lstsq(self.N, z - self.z0, rcond=None)
        return theta, float(np.abs(self.z0 + self.N @ theta - z).max())


def _unknowns(r: int, form: str) -> list:
    unk = [("q", i, j) for i in range(r) for j in range(i + 1, r)]
    for i in range(r):
        for j in range(i, r):
            if form == "restricted" and i == 0 and j > 0:
                continue
            unk.append(("h", i, j))
    return unk


def order_conditions(p: int, r: int, form: str):
    """Exact rational system A z = b for the boundary accuracy conditions."""
    a = INTERIOR[p]
    unk = _unknowns(r, form)
    idx = {u: n for n, u in enumerate(unk)}
    x = [Fraction(v) for v in range(1, r + p + 1)]
    rows, rhs = [], []
    for k in range(2 * p):
        for i in range(r):
            row = [Fraction(0)] * len(unk)
            const = Fraction(-1, 2) * x[0] ** k if i == 0 else Fraction(0)
            for j in range(r):
                if j > i:
                    row[idx[("q", i, j)]] += x[j] ** k
                elif j < i:
                    row[idx[("q", j, i)]] -= x[j] ** k
            for j in range(r, r + p):
                if i >= p and j - i <= p:
                    const += a[j - i - 1] * x[j] ** k
            if k > 0:
                for j in range(r):
                    key = ("h", min(i, j), max(i, j))
                    if key in idx:
                        row[idx[key]] -= k * x[j] ** (k - 1)
            rows.append(row)
            rhs.append(-const)
    return unk, rows, rhs


def build_family(p: int, form: str = "restricted", r: int | None = None) -> Family:
    """Solve the accuracy conditions exactly and return the affine closure family."""
    if r is None:
        r = 2 * p + 1 if form == "restricted" else 2 * p
    unk, rows, rhs = order_conditions(p, r, form)
    m, n = len(rows), len(unk)
    q = lambda v: QQ(v.numerator, v.denominator)
    aug = DomainMatrix([[q(v) for v in row] + [q(c)] for row, c in zip(rows, rhs)], (m, n + 1), QQ)
    rref, pivots = aug.rref()
    if n in pivots:
        raise ValueError("accuracy conditions are inconsistent")
    R = rref.to_Matrix()
    free = [j for j in range(n) if j not in pivots]
    z0 = np.zeros(n)
    for row, pc in enumerate(pivots):
        z0[pc] = float(R[row, n])
    N = np.zeros((n, len(free)))
    for c, fj in enumerate(free):
        N[fj, c] = 1.0
        for row, pc in enumerate(pivots):
            N[pc, c] = -float(R[row, fj])
    A = np.array([[float(v) for v in row] for row in rows])
    b = np.array([float(v) for v in rhs])
    return Family(p, r, form, unk, A, b, z0, N)
