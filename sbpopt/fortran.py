"""Evaluate the generated Fortran closure subroutine from Python.

``fortran/dirichlet_sbp43r.f90`` is emitted by ``symbolic/wolfram/emit_fortran_sbp43r.wls``
from the restricted SBP(4,3) solution, with the three free parameters
(a0, a1, a2) = (q04, q14, l41) left symbolic. This module interprets its straight-line
assignments in double precision so the generated code can be checked against the
order conditions and against the closure CSVs without a Fortran compiler.
"""
from __future__ import annotations

import math
import re
from pathlib import Path

import numpy as np

F90 = Path(__file__).resolve().parents[1] / "fortran" / "dirichlet_sbp43r.f90"

_ASSIGN = re.compile(r"^\s*(t\d+|lhs\(\s*-?\d+\))\s*=\s*(.+)$")
_DLIT = re.compile(r"(\d\.?\d*)d([+-]?\d+)")


def _statements(text: str) -> list[str]:
    """Join free-form continuation lines and return executable statements."""
    out, buf = [], ""
    for line in text.splitlines():
        s = line.rstrip()
        if s.endswith("&"):
            buf += s[:-1] + " "
            continue
        out.append(buf + s.strip())
        buf = ""
    return out


def boundary_block(a0: float, a1: float, a2: float, path: Path | str = F90) -> np.ndarray:
    """Left-wall 5 x 7 block of D1 (unit spacing) produced by the Fortran subroutine."""
    text = Path(path).read_text()
    left = text.split("case (rwall)")[0]
    env = {"a0": a0, "a1": a1, "a2": a2, "Sqrt": math.sqrt, "sqrt": math.sqrt}
    block = np.zeros((5, 7))
    row = -1
    for st in _statements(left):
        m_case = re.match(r"case \((\d)\)", st)
        if m_case:
            row = int(m_case.group(1)) - 1
            continue
        m = _ASSIGN.match(st)
        if not m:
            continue
        lhs, rhs = m.group(1), _DLIT.sub(r"\1e\2", m.group(2))
        val = eval(rhs, {"__builtins__": {}}, env)
        if lhs.startswith("t"):
            env[lhs] = val
        else:
            offset = int(lhs[4:-1])
            block[row, row + offset] = val
    return block


def family_fit(block: np.ndarray, family):
    """Member of ``family`` whose D1 block H0^{-1} Q0 matches ``block``.

    Q0 = H0 B is linear in the family coordinates, so the fit is a single linear
    least-squares solve. Returns (closure, max abs mismatch of H0^{-1} Q0 - B). A mismatch
    at round-off shows that the Cholesky-variable solution emitted to Fortran and the
    linear parameterization in :mod:`sbpopt.family` describe the same closure.
    """
    def residual(theta):
        cl = family.closure(theta)
        return (cl.Q0 - cl.H0 @ block).ravel()

    r0 = residual(np.zeros(family.n_free))
    J = np.column_stack([residual(e) - r0 for e in np.eye(family.n_free)])
    theta, *_ = np.linalg.lstsq(J, -r0, rcond=None)
    cl = family.closure(theta, "fortran")
    return cl, float(np.abs(np.linalg.solve(cl.H0, cl.Q0) - block).max())
