"""Phase 1b: division without a norm + symmetry readout. Pre-registered verdict.

    python run_phase1b.py   (~5 min on CPU)
"""
import json
import pathlib

import numpy as np

from algebra_search.classify import profile
from algebra_search.division import search_division
from algebra_search.search import search
from algebra_search.symmetry import conjugation_matrix, derivations, killing_form, lie_rank

MAX_N = 9
CRITERIA = {  # fixed before running (docs/poc_roadmap.md, plan Phase 1b)
    "division_dims": [1, 2, 4, 8],
    "der_dims": {1: 0, 2: 0, 4: 3, 8: 14},
    "rank": {4: 1, 8: 2},
}


def symmetry_readout(C):
    basis, amb = derivations(C)
    out = {"der_dim": len(basis), "ambiguous": bool(amb)}
    if len(basis):
        out["killing_negative_definite"] = bool(np.all(np.linalg.eigvalsh(killing_form(basis)) < -1e-9))
        out["rank"] = lie_rank(basis)
    return out


def main():
    res = {"division_search": [], "symmetry_of_division_solutions": {},
           "symmetry_of_phase1_composition_solutions": {}}
    found = []
    for n in range(1, MAX_N + 1):
        r = search_division(n, restarts=6, seed=0)
        score = 1 - r.best_loss
        print(f"division n={n}  {'FOUND' if r.solved else 'none '}  best_score={score:.3e}  "
              f"restarts={r.restarts}  {r.seconds:.1f}s", flush=True)
        row = {"n": n, "solved": r.solved, "best_score": score, "restarts": r.restarts}
        if r.solved:
            found.append(n)
            C = r.solutions[0]
            row["profile"] = {k: v for k, v in profile(C).items()
                              if k in ("commutative", "associative", "alternative", "composition")}
            res["symmetry_of_division_solutions"][n] = symmetry_readout(C)
        res["division_search"].append(row)

    # Symmetry readout on blind Phase-1 composition solutions (fresh search, not reference tables)
    for n in (1, 2, 4, 8):
        C = search(n, ["composition"], restarts=10, stop_after=1).solutions[0]
        sym = symmetry_readout(C)
        if n == 4:
            rng = np.random.default_rng(0)
            ok = True
            for _ in range(20):
                q = rng.normal(size=4)
                q /= np.linalg.norm(q)
                M = conjugation_matrix(C, q)
                ok &= np.allclose(M.T @ M, np.eye(3), atol=1e-7) and np.isclose(np.linalg.det(M), 1)
                ok &= np.allclose(M, conjugation_matrix(C, -q), atol=1e-9)
            sym["conjugation_is_SO3_double_cover"] = bool(ok)
        res["symmetry_of_phase1_composition_solutions"][n] = sym
        print(f"symmetry of blind composition solution n={n}: {sym}", flush=True)

    sym1 = res["symmetry_of_phase1_composition_solutions"]
    verdict = {
        "division_dims_match": found == CRITERIA["division_dims"],
        "der_dims_match": all(sym1[n]["der_dim"] == d for n, d in CRITERIA["der_dims"].items()),
        "killing_negative_definite": all(sym1[n].get("killing_negative_definite") for n in (4, 8)),
        "ranks_match": all(sym1[n].get("rank") == k for n, k in CRITERIA["rank"].items()),
        "double_cover": sym1[4].get("conjugation_is_SO3_double_cover", False),
        "no_ambiguous_nullspace": not any(s["ambiguous"] for s in sym1.values()),
    }
    verdict["PASS"] = all(verdict.values())
    res["criteria"], res["verdict"], res["division_dims_found"] = CRITERIA, verdict, found
    print("\nVERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase1b_results.json").write_text(
        json.dumps(res, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)),
        encoding="utf-8")


if __name__ == "__main__":
    main()
