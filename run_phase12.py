"""Phase 12: fuzzy-spectral readout at larger N (docs/phase12_criteria.md).
    python run_phase12.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402

from algebra_search import readout  # noqa: E402
from algebra_search.albert import jordan_tensor  # noqa: E402
from algebra_search.core import reference  # noqa: E402
from algebra_search.fuzzy_blocks import r1_blocks_at_k  # noqa: E402
from algebra_search.readout import killing_orthonormal, su3_generators  # noqa: E402
from algebra_search.symmetry import derivations  # noqa: E402

readout.SYM_MAX = 20000


def main():
    t0 = time.time()
    out = {"E1_su3": [], "E2_f4": None}
    T3 = su3_generators(reference("O"))
    for k in range(4, 11):
        r = r1_blocks_at_k(T3, k)
        out["E1_su3"].append(r)
        print(f"E1 su(3) k={k}: {r}  ({time.time() - t0:.0f}s)", flush=True)
    Tf4 = killing_orthonormal(derivations(jordan_tensor(reference("O")))[0])
    out["E2_f4"] = r1_blocks_at_k(Tf4, 2)
    print(f"E2 f4 k=2: {out['E2_f4']}  ({time.time() - t0:.0f}s)", flush=True)

    s = {r["k"]: r for r in out["E1_su3"]}
    gap = lambda r: abs(r["weyl"] - r["heat"])
    converging = abs(s[10]["R1"] - 4) < abs(s[6]["R1"] - 4) and gap(s[10]) < gap(s[6])
    R1_A = 0.0 + 2.0017 + s[10]["R1"]              # u(1) 0 (rule), su(2) Phase 7 value, su(3) extended
    phase7_others = {"R2": 12.0, "R3": None}
    j3 = {"R1_fuzzy": out["E2_f4"]["R1"], "R2_generic_orbit": 24.0, "R3_finite_graph": None,
          "L3_rank": 4.0, "L4_group_dim": 52.0, "L7_jordan_degree": 3.0}
    defined = [v for v in j3.values() if v is not None]
    verdict = {
        "E1_su3_converging_to_4": bool(converging),
        "E1_su3_R1_at_k10": s[10]["R1"],
        "E2_f4_R1_at_k2": out["E2_f4"]["R1"],
        "E3_R1_CxHxO_extended": R1_A,
        "E3_phase7_conclusion_changes": abs(R1_A - 12.0) <= 0.5,      # would agree with R2 only if ~12
        "E4_J3O_values": j3,
        "E4_any_agreement": any(abs(a - b) <= 0.5 for i, a in enumerate(defined) for b in defined[i + 1:]),
    }
    out["verdict"] = verdict
    print("VERDICT:", json.dumps(verdict, indent=1, default=float))
    pathlib.Path("results/phase12_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
