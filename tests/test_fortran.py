"""The generated Fortran closure subroutine reproduces an SBP(4,3) family member."""
import numpy as np
import pytest

from sbpopt.family import build_family
from sbpopt.fortran import F90, boundary_block, family_fit
from sbpopt.stability import is_spd

X = np.arange(1.0, 8.0)


@pytest.mark.parametrize("a", [(0.0, -1.0, 1.0), (0.1, -0.5, 0.8), (-0.05, 0.2, 1.3)])
def test_fortran_block_is_exact_through_cubics(a):
    B = boundary_block(*a)
    for k in range(4):
        exact = k * X[:5] ** (k - 1) if k else 0.0
        assert np.abs(B @ X**k - exact).max() < 1e-10


def test_first_row_is_third_order_one_sided_difference():
    B = boundary_block(0.0, -1.0, 1.0)
    np.testing.assert_allclose(B[0, :4], [-11 / 6, 3, -3 / 2, 1 / 3], atol=1e-14)


@pytest.mark.parametrize("a", [(0.0, -1.0, 1.0), (0.1, -0.5, 0.8)])
def test_fortran_block_matches_linear_family(a):
    cl, mismatch = family_fit(boundary_block(*a), build_family(2, "restricted"))
    assert mismatch < 1e-10 and is_spd(cl.H0)


def test_all_literals_are_double_precision():
    import re
    src = F90.read_text()
    assert not re.search(r"(?<![\w.])\d+\.\d*(?:[eE][+-]?\d+)?(?![\w.d])", src)
