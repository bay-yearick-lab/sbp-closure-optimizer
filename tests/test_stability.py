"""Injection eigenvalue test and discrete energy identity."""
import numpy as np
import pytest

from sbpopt.family import build_family
from sbpopt.operators import load_closure
from sbpopt.stability import energy_history, energy_identity_residual, max_real_part


@pytest.mark.parametrize("name", ["sbp43_full", "sbp43_restricted", "sbp65_restricted",
                                  "sbp43_restricted_optimized", "sbp65_restricted_optimized"])
def test_no_right_half_plane_eigenvalues(name):
    assert max_real_part(load_closure(name)) <= 1e-10


@pytest.mark.parametrize("name,lower", [("sbp65_full", 0.4), ("sbp87_full", 6.0)])
def test_full_norm_closures_fail_under_injection(name, lower):
    assert max_real_part(load_closure(name)) > lower


@pytest.mark.parametrize("p", [2, 3])
def test_energy_identity_holds_for_every_spd_restricted_member(p):
    fam = build_family(p, "restricted")
    theta, _ = fam.coordinates(load_closure("sbp43_restricted_optimized" if p == 2 else "sbp65_restricted_optimized"))
    rng = np.random.default_rng(0)
    checked = 0
    for _ in range(50):
        cl = fam.closure(theta + rng.normal(scale=0.002, size=theta.size))
        if np.linalg.eigvalsh(cl.H0).min() <= 0:
            continue
        assert energy_identity_residual(cl) < 1e-9
        assert max_real_part(cl, sizes=(31,)) <= 1e-10
        checked += 1
    assert checked > 25


def test_energy_is_nonincreasing_for_restricted_and_grows_for_full_sbp65():
    t = np.linspace(0.0, 20.0, 201)
    e_stable = energy_history(load_closure("sbp65_restricted"), 61, t)
    e_full = energy_history(load_closure("sbp65_full"), 61, t)
    assert np.all(np.diff(e_stable) <= 1e-12)
    assert e_full[-1] > 1e3
