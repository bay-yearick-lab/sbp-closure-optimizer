"""Exact closure families from the linear accuracy conditions."""
import numpy as np
import pytest

from sbpopt.family import build_family
from sbpopt.operators import accuracy_residuals, load_closure, sbp_residual


@pytest.mark.parametrize("p,form,free", [(2, "full", 2), (2, "restricted", 3), (3, "full", 3),
                                         (3, "restricted", 4), (4, "full", 4), (4, "restricted", 5)])
def test_free_parameter_count(p, form, free):
    assert build_family(p, form).n_free == free


@pytest.mark.parametrize("name,p,form", [("sbp43_full", 2, "full"), ("sbp43_restricted", 2, "restricted"),
                                         ("sbp65_full", 3, "full"), ("sbp65_restricted", 3, "restricted"),
                                         ("sbp87_full", 4, "full")])
def test_symbolic_closures_lie_in_linear_family(name, p, form):
    fam = build_family(p, form)
    cl = load_closure(name)
    _, mismatch = fam.coordinates(cl)
    # The fit residual is absolute, so measure it against the size of the closure's
    # coefficients: sbp65_restricted has entries up to ~260, where 1e-10 absolute is
    # ~4e-13 relative, i.e. round-off. All closures fit to ~1e-13 relative.
    z = np.array([cl.Q0[i, j] if k == "q" else cl.H0[i, j] for k, i, j in fam.unknowns])
    assert mismatch / np.abs(z).max() < 1e-12


@pytest.mark.parametrize("p", [2, 3, 4])
def test_every_family_member_is_sbp_and_accurate(p):
    fam = build_family(p, "restricted")
    rng = np.random.default_rng(p)
    for _ in range(5):
        cl = fam.closure(rng.uniform(-2, 2, fam.n_free))
        assert sbp_residual(cl) < 1e-13
        z = np.array([cl.Q0[i, j] if k == "q" else cl.H0[i, j] for k, i, j in fam.unknowns])
        scale = np.abs(fam.A) @ np.abs(z) + np.abs(fam.b)
        assert (np.abs(fam.A @ z - fam.b) / scale).max() < 1e-12
        if np.linalg.eigvalsh(cl.H0).min() > 0:
            assert accuracy_residuals(cl)[:2 * p].max() < 1e-6
