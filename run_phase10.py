"""Phase 10: does an intrinsic principle fix the number of copies m? (docs/phase10_criteria.md)
    python run_phase10.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402

from algebra_search.core import reference  # noqa: E402
from algebra_search.multiplicity import (jordan_identity_residual, max_jordan_size,  # noqa: E402
                                         minimal_copies_for_spectral_locality, triality_classes)

N_MAX = 5


def main():
    out = {"M1_triality": {}, "M4_jordan": {}}
    for name in "RCHO":
        out["M1_triality"][name] = triality_classes(reference(name))
        mj = max_jordan_size(reference(name), n_max=N_MAX)
        out["M4_jordan"][name] = {"max_n": mj if mj < N_MAX else f">= {N_MAX} (no bound found)",
                                  "residual_at_max_plus_1": jordan_identity_residual(reference(name), min(mj + 1, N_MAX))}
        print(f"{name}: triality {out['M1_triality'][name]}   Jordan max n {out['M4_jordan'][name]['max_n']}", flush=True)
    M1 = out["M1_triality"]["O"]["classes"]
    M3 = minimal_copies_for_spectral_locality()
    M4 = max_jordan_size(reference("O"), n_max=N_MAX)
    values = {"M1_triality_classes_O": M1, "M3_spectral_minimum": M3, "M4_exceptional_jordan": M4}
    structural_M1 = all(out["M1_triality"][k]["classes"] == M1 for k in "CHO")
    verdict = {
        "values": values,
        "global_agreement": len(set(values.values())) == 1,
        "agreeing_groups": [[k for k, v in values.items() if v == x] for x in sorted(set(values.values()))
                            if sum(v == x for v in values.values()) > 1],
        "M1_is_structural_(same_for_C_H_O)": structural_M1,
        "conclusion": ("m determined" if len(set(values.values())) == 1 else
                       "undetermined: intrinsic principles do not agree on m"),
    }
    out["verdict"] = verdict
    print("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase10_results.json").write_text(json.dumps(out, indent=2, default=str), encoding="utf-8")


if __name__ == "__main__":
    main()
