"""The free-parameter search returns verified, stable, more accurate closures."""
from sbpopt.family import build_family
from sbpopt.operators import load_closure
from sbpopt.search import search, truncation_constant


def test_search_improves_truncation_constant_and_stays_stable():
    fam = build_family(2, "restricted")
    cands = search(fam, starts=4)
    assert cands and all(c.stable for c in cands)
    assert cands[0].truncation < 0.2 * truncation_constant(load_closure("sbp43_restricted"))
