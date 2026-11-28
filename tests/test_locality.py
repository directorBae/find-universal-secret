"""Phase 8 controls K5-K9 (docs/phase8_criteria.md)."""
import numpy as np

from algebra_search.core import left_mult_matrix, reference
from algebra_search.locality import l2_raag_dimension, l3_rank, l4_dimension, zm_shell
from algebra_search.readout import g2_generators, group_algebra_generators, su2_generators, su3_generators

H, O = reference("H"), reference("O")


def test_zm_shell_small_cases():
    assert [zm_shell(1, r) for r in range(4)] == [1, 2, 2, 2]
    assert [zm_shell(2, r) for r in range(4)] == [1, 4, 8, 12]


def test_K5_commuting_group_algebra_generators():
    assert abs(l2_raag_dimension(group_algebra_generators((30, 30)))["L2"] - 2) <= 0.1


def test_K6_quaternion_generators_signless_commute():
    gens = [left_mult_matrix(H, np.eye(4)[a]) for a in (1, 2)]
    assert abs(l2_raag_dimension(gens)["L2"] - 2) <= 0.1


def test_K7_ranks():
    assert (l3_rank([su2_generators(H)]), l3_rank([su3_generators(O)]), l3_rank([g2_generators(O)])) == (1, 2, 2)


def test_K8_dimensions():
    assert (l4_dimension([su2_generators(H)]), l4_dimension([su3_generators(O)])) == (3, 8)


def test_K9_non_commuting_generators_have_no_finite_dimension():
    rng = np.random.default_rng(0)
    a, b = (np.linalg.qr(rng.normal(size=(4, 4)))[0] for _ in range(2))
    assert l2_raag_dimension([a, b])["L2"] is None
