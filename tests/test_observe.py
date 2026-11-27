"""E1: the dictionary on reference algebras (pre-registered controls)."""
import pytest

from algebra_search.core import reference
from algebra_search.laws import cayley_dickson
from algebra_search.observe import factor_features, fitness, observables

R, C, H, O = (reference(k) for k in "RCHO")
SPLIT_C, SPLIT_O = cayley_dickson([1]), cayley_dickson([-1, -1, 1])
F = {name: factor_features(T) for name, T in
     {"R": R, "C": C, "H": H, "O": O, "sC": SPLIT_C, "sO": SPLIT_O}.items()}


def score(*names):
    return sum(observables([F[n] for n in names]).values())


def test_dixon_scores_six():
    assert score("C", "H", "O") == 6


@pytest.mark.parametrize("S", ["R", "H", "sC"])
def test_wrong_spacetime_factor_fails_obs1(S):
    assert not observables([F[S], F["H"], F["O"]])["OBS-1_3+1_lorentzian"]


def test_missing_internal_factors():
    assert not observables([F["C"], F["O"]])["OBS-6_su2"]
    assert not observables([F["C"], F["H"]])["OBS-5_su3"]


def test_split_octonions_not_compact_su3():
    assert not F["sO"]["su3"] and F["O"]["su3"]


def test_herm2_signatures():
    assert F["C"]["herm2_signature"] == (1, 3)
    assert F["R"]["herm2_signature"] == (1, 2)
    assert F["H"]["herm2_signature"] == (1, 5)
    assert F["O"]["herm2_signature"] == (1, 9)
    assert F["sC"]["herm2_signature"] == (2, 2)


def test_occam_prefers_smaller():
    assert fitness([F["C"], F["H"], F["O"]]) > fitness([F["C"], F["H"], F["O"], F["H"]])


def test_crossover_combines_internal_factors_from_both_parents():
    """Regression for the v1 defect: (C; H) x (C; O) must be able to yield (C; H, O)."""
    import random
    from algebra_search.evolve import Gene, crossover
    c, h, o = (Gene(n, frozenset({"composition"})) for n in (2, 4, 8))
    rng = random.Random(0)
    children = {frozenset(crossover((c, h), (c, o), rng)[1:]) for _ in range(20)}
    assert frozenset({h, o}) in children
