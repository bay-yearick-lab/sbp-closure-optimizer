"""SBP structure and boundary accuracy of every closure in closures/."""
import numpy as np
import pytest

from sbpopt.operators import CATALOG, accuracy_residuals, convergence, load_closure, observed_order, sbp_residual
from sbpopt.stability import is_spd

NAMES = list(CATALOG)


@pytest.mark.parametrize("name", NAMES)
def test_q_plus_qt_is_boundary_matrix(name):
    assert sbp_residual(load_closure(name)) < 1e-13


@pytest.mark.parametrize("name", NAMES)
def test_norm_block_is_spd(name):
    assert is_spd(load_closure(name).H0)


@pytest.mark.parametrize("name", NAMES)
def test_exact_for_polynomials_up_to_boundary_order(name):
    cl = load_closure(name)
    assert accuracy_residuals(cl)[:2 * cl.p].max() < 1e-9


@pytest.mark.parametrize("name", [n for n in NAMES if CATALOG[n][2] == "restricted"])
def test_restricted_first_row_of_norm_is_decoupled(name):
    H0 = load_closure(name).H0
    assert np.all(H0[0, 1:] == 0.0) and np.all(H0[1:, 0] == 0.0)


@pytest.mark.parametrize("name,order", [("sbp43_restricted", 3), ("sbp65_restricted", 5), ("sbp87_full", 7),
                                        ("sbp43_restricted_optimized", 3), ("sbp65_restricted_optimized", 5)])
def test_linf_convergence_matches_boundary_order(name, order):
    n, e = convergence(load_closure(name))
    assert abs(observed_order(n, e) - order) < 0.2


@pytest.mark.parametrize("name", ["sbp43_full", "sbp43_restricted", "sbp65_full", "sbp65_restricted", "sbp87_full"])
def test_quadrature_weights_give_discrete_conservation(name):
    """w = row sums of H0, and the columns of W D1 telescope to (-1, 0, ..., 0, 1)."""
    from sbpopt.operators import CLOSURE_DIR, derivative

    cl = load_closure(name)
    w = np.loadtxt(CLOSURE_DIR / f"{name}_w.csv")[:cl.r]
    np.testing.assert_allclose(w, cl.H0.sum(axis=1), atol=1e-13)
    n = 60
    W = np.ones(n)
    W[:cl.r], W[-cl.r:] = w, w[::-1]
    target = np.zeros(n)
    target[0], target[-1] = -1.0, 1.0
    assert np.abs(W @ derivative(cl, n) - target).max() < 1e-12
