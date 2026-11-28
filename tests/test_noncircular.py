"""C1: the Phase 6c score path contains no excluded (4D-presupposing) ingredient."""
import inspect

from algebra_search import observe
from algebra_search.evolve import crossover_roleless

BANNED = ["herm2", "f3_graviton", "OBS-1", "OBS-2", "OBS-3", "spinor", "polaris", "features[0]",
          "internal", "D - 2", "fitness(", "observables("]


def test_noncircular_score_uses_no_excluded_ingredient():
    for fn in (observe.noncircular_observables, observe.noncircular_fitness):
        src = inspect.getsource(fn).split('"""')[-1]
        body = "\n".join(l for l in src.splitlines() if not l.strip().startswith("#"))
        for word in BANNED:
            assert word not in body.replace("noncircular_observables(", "").replace(
                "def noncircular_fitness(", ""), (fn.__name__, word)


def test_roleless_crossover_has_no_privileged_position():
    import random
    src = inspect.getsource(crossover_roleless)
    assert "a[0]" not in src and "[1:]" not in src
    a, b = ("x", "y"), ("z",)
    rng = random.Random(0)
    firsts = {crossover_roleless(a, b, rng)[0] for _ in range(50)}
    assert firsts == {"x", "y", "z"}
