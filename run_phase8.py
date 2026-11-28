"""Phase 8: locality-rule ensemble on A = C (x) H (x) O (docs/phase8_criteria.md).
    python run_phase8.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import itertools  # noqa: E402
import json  # noqa: E402
import pathlib  # noqa: E402

import numpy as np  # noqa: E402

from algebra_search.core import left_mult_matrix, reference  # noqa: E402
from algebra_search.locality import commutation_graph, l2_raag_dimension, l3_rank, l4_dimension  # noqa: E402
from algebra_search.readout import (generator_graph, r1_spectral, r2_orbit, r3_entanglement,  # noqa: E402
                                    su2_generators, su3_generators, tensor_generators, u1_generators)

AGREE = 0.5


def kron_all(ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def main():
    C, H, O = reference("C"), reference("H"), reference("O")
    I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
    gens = [kron_all([left_mult_matrix(C, np.eye(2)[1]), I4, I8])]
    gens += [kron_all([I2, left_mult_matrix(H, np.eye(4)[a]), I8]) for a in (1, 2)]
    gens += [kron_all([I2, I4, left_mult_matrix(O, np.eye(8)[a])]) for a in (1, 2, 4)]
    sym = [u1_generators(C), su2_generators(H), su3_generators(O)]

    L1 = r3_entanglement(generator_graph(gens))
    L2 = l2_raag_dimension(gens)
    L3 = l3_rank(sym)                         # computed numerically for every block, incl. u(1)
    L4 = l4_dimension(sym)
    L5 = sum(r1_spectral(T)["R1"] for T in sym)
    L6 = r2_orbit(tensor_generators(sym))
    values = {"L1_finite_cayley": L1["R3"], "L2_free_commutation": L2["L2"], "L3_rank_lattice": float(L3),
              "L4_group_manifold": float(L4), "L5_fuzzy_spectral": float(L5), "L6_generic_orbit": float(L6)}
    print("commutation graph of the 6 generators (signless):")
    print(commutation_graph(gens).astype(int))
    for k, v in values.items():
        print(f"  {k:22s} {v}")

    defined = {k: v for k, v in values.items() if v is not None}
    names = list(defined)
    cliques = []
    for size in range(len(names), 1, -1):
        for combo in itertools.combinations(names, size):
            vals = [defined[c] for c in combo]
            if max(vals) - min(vals) <= AGREE and not any(set(combo) <= set(c) for c in cliques):
                cliques.append(combo)
    all_agree = len(defined) == len(values) and len(cliques) > 0 and len(cliques[0]) == len(values)
    verdict = {
        "values": values,
        "all_defined": len(defined) == len(values),
        "global_agreement": bool(all_agree),
        "agreeing_groups": [list(c) for c in cliques],
        "conclusion": "dimension determined" if all_agree else
                      "undetermined: the dimension depends on which locality rule is chosen",
        "L3_value_4_is_a_known_coincidence_candidate": abs(L3 - 4) < 1e-9,
    }
    print("VERDICT:", json.dumps(verdict, indent=1, default=float))
    out = {"L1": L1, "L2": L2, "values": values, "verdict": verdict}
    pathlib.Path("results/phase8_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
