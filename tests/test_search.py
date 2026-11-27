import numpy as np

from algebra_search.classify import multiplication_is_rotation, profile
from algebra_search.core import reference
from algebra_search.search import search


def test_blind_search_finds_complex_numbers_in_dim_2():
    r = search(2, ["commutative", "associative", "composition"], restarts=5, stop_after=1)
    assert r.solved
    p = profile(r.solutions[0])
    assert p["isomorphic_to"] == "C"
    assert p["rotation_angle_deg"] == [90.0]
    assert p["order_of_rotation"] == 4


def test_no_composition_algebra_in_dim_3():
    r = search(3, ["composition"], restarts=10)
    assert not r.solved and r.best_loss > 1.0


def test_quaternions_found_without_asking_for_associativity():
    r = search(4, ["composition"], restarts=10, stop_after=1)
    p = profile(r.solutions[0])
    assert p["associative"] and not p["commutative"] and p["isomorphic_to"] == "H"


def test_multiplication_by_unit_element_rotates_by_its_angle():
    for name in ("C", "H", "O"):
        assert multiplication_is_rotation(reference(name)) < 1e-9
