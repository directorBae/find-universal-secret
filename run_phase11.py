"""Phase 11: dimension readouts on the exceptional Jordan algebra J3(O) (docs/phase11_criteria.md).
    python run_phase11.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import itertools  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402

import numpy as np  # noqa: E402

from algebra_search.albert import jordan_degree, jordan_tensor, unit_coords  # noqa: E402
from algebra_search.core import reference  # noqa: E402
from algebra_search.readout import (choose_k, fuzzy_spectrum, killing_orthonormal, r1_spectral,  # noqa: E402
                                    r2_orbit, top_component)
from algebra_search.symmetry import derivations, lie_rank  # noqa: E402

AGREE, MIN_LEVELS = 0.5, 10


def r1_with_level_rule(T):
    k = choose_k(T)
    t = top_component(T, k)
    w = fuzzy_spectrum(t)
    nz = w[w > 1e-9 * w.max()]
    levels = int(1 + np.sum(np.diff(np.sort(nz)) > 1e-6 * nz.max())) if len(nz) else 0
    if levels < MIN_LEVELS:
        return {"k": k, "N": t.shape[1], "levels": levels, "R1": None, "note": "undefined (finite size)"}
    r = r1_spectral(T)
    r["levels"] = levels
    return r


def main():
    rows = {}
    for name in "RCHO":
        K = reference(name)
        J = jordan_tensor(K)
        der, _ = derivations(J)
        T = killing_orthonormal(der)
        R1 = r1_with_level_rule(T)
        vals = {"R1_fuzzy": R1["R1"], "R2_generic_orbit": float(r2_orbit(der)),
                "R3_finite_graph": None, "L3_rank": float(lie_rank(der)), "L4_group_dim": float(len(der)),
                "L7_jordan_degree": float(jordan_degree(J, unit_coords(K)))}
        rows[name] = {"dim_J": J.shape[0], "R1_detail": R1, "values": vals}
        print(f"J3({name}) dim {J.shape[0]}: {vals}   R1 detail {R1}", flush=True)

    vals = rows["O"]["values"]
    defined = {k: v for k, v in vals.items() if v is not None}
    groups = []
    for size in range(len(defined), 1, -1):
        for combo in itertools.combinations(defined, size):
            v = [defined[c] for c in combo]
            if max(v) - min(v) <= AGREE and not any(set(combo) <= set(g) for g in groups):
                groups.append(combo)
    all_agree = len(defined) == len(vals) and groups and len(groups[0]) == len(vals)
    verdict = {"values_J3O": vals, "all_defined": len(defined) == len(vals), "global_agreement": bool(all_agree),
               "agreeing_groups": [list(g) for g in groups],
               "conclusion": "dimension determined" if all_agree else
                             "undetermined: readouts on J3(O) do not agree",
               "L3_rank_4_coincidence_candidate": vals["L3_rank"] == 4.0}
    print("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase11_results.json").write_text(
        json.dumps({"rows": rows, "verdict": verdict}, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)),
        encoding="utf-8")


if __name__ == "__main__":
    main()
