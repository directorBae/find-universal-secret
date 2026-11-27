from math import comb

import pytest

from algebra_search.spacetime import (bivector_census, f2_stable_orbits, f3_graviton_polarisations,
                                      lorentz_readout, rotor_check, three_plus_one_filter)


@pytest.mark.parametrize("p,q", [(2, 0), (1, 1), (3, 1), (1, 3), (2, 2), (4, 0)])
def test_bivector_census(p, q):
    c = bivector_census(p, q)
    assert c == {"rotation": comb(p, 2) + comb(q, 2), "boost": p * q, "other": 0}


@pytest.mark.parametrize("p,q", [(3, 0), (1, 3), (2, 2)])
def test_lorentz_readout(p, q):
    r = lorentz_readout(p, q)
    n = p + q
    assert r["dim"] == n * (n - 1) // 2 and r["closed"] and r["preserves_eta"]
    assert (r["killing_neg"], r["killing_pos"]) == (comb(p, 2) + comb(q, 2), p * q)


def test_rotor_is_lorentz_and_double_cover():
    assert rotor_check(1, 3, trials=3)["max_error"] < 1e-8


def test_orbit_filter_and_polarisations():
    assert [f2_stable_orbits(n) for n in (1, 2, 3, 4, 5)] == [True, True, True, False, False]
    assert [f3_graviton_polarisations(D) for D in (3, 4, 5)] == [0, 2, 5]


def test_only_3_plus_1_survives():
    passing = {(r["n_plus"], r["n_minus"]) for r in three_plus_one_filter(6) if r["all"]}
    assert passing == {(3, 1), (1, 3)}
