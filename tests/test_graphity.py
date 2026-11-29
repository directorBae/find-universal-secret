"""Phase 13 controls G1-G3 and incremental-count correctness."""
from algebra_search.graphity import (SwapGraph, anneal, k66_union_edges, measure, random_regular_edges, recount_c4,
                                     to_sparse, torus_edges)


def test_incremental_c4_matches_recount():
    g = SwapGraph(random_regular_edges(200, 6, seed=3), 200)
    assert g.c4 == recount_c4(g)
    anneal(g, steps=5000, seed=1)
    assert g.c4 == recount_c4(g)
    assert all(len(nb) == 6 for nb in g.adj)          # degree preserved


def test_constraint_respected():
    g = SwapGraph(torus_edges(6), 216, max_codeg=2)
    anneal(g, steps=5000, seed=2)
    assert max(g.codeg.values()) <= 2


def test_G1_torus_dimension_three():
    r = measure(to_sparse(SwapGraph(torus_edges(10), 1000)))
    assert abs(r["dimension"] - 3) <= 0.3


def test_G2_energy_ordering():
    assert SwapGraph(k66_union_edges(83), 996).c4 > SwapGraph(torus_edges(10), 1000).c4 == 3000


def test_G3_random_regular_undefined():
    assert measure(to_sparse(SwapGraph(random_regular_edges(1000, 6), 1000)))["dimension"] is None
