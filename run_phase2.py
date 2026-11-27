"""Phase 2: Clifford algebras from v^2 = Q(v). Pre-registered verdict.

    python run_phase2.py   (~3 min on CPU)
"""
import json
import pathlib
import sys
import time

sys.path.insert(0, "tests")
from test_clifford import textbook  # scoring only  # noqa: E402

from algebra_search.clifford import bivector_square, clifford_tensor, closure_dimension, even_subalgebra  # noqa: E402
from algebra_search.reps import min_real_rep_dim  # noqa: E402
from algebra_search.structure import classify  # noqa: E402

MAX_N = 8
# minimal real irreducible rep dims implied by the table: M_m(R)->m, M_m(C)->2m, M_m(H)->4m
REP_CASES = [(1, 0), (0, 1), (2, 0), (1, 1), (0, 2), (3, 0), (0, 3), (3, 1), (1, 3)]


def expected_rep_dim(p, q):
    t = textbook(p, q).split("+")[0]
    m, K = int(t[1:t.index("(")]), t[t.index("(") + 1]
    return m * {"R": 1, "C": 2, "H": 4}[K]


def main():
    out = {"closure": {}, "bott": [], "reps": [], "even": {}, "bivectors": {}}
    for n in range(0, MAX_N + 1):
        out["closure"][n] = closure_dimension([1.0] * n)
    print("closure dims:", out["closure"], flush=True)

    t0 = time.time()
    for n in range(0, MAX_N + 1):
        for q in range(0, n + 1):
            p = n - q
            got, exp = classify(clifford_tensor(p, q)), textbook(p, q)
            out["bott"].append({"p": p, "q": q, "classified": got, "textbook": exp, "match": got == exp})
        print(f"n={n} classified ({time.time() - t0:.0f}s)", flush=True)

    out["even"] = {"Cl+(2,0)": classify(even_subalgebra(2, 0)), "Cl+(3,0)": classify(even_subalgebra(3, 0)),
                   "Cl+(1,3)": classify(even_subalgebra(1, 3)), "Cl+(3,1)": classify(even_subalgebra(3, 1))}
    out["bivectors"] = {"(2,0)": bivector_square(2, 0), "(1,1)": bivector_square(1, 1)}

    for p, q in REP_CASES:
        k = min_real_rep_dim(p, q, kmax=8)
        out["reps"].append({"p": p, "q": q, "found_k": k, "expected_k": expected_rep_dim(p, q)})
        print(f"min real rep Cl({p},{q}): found {k}, expected {expected_rep_dim(p, q)}", flush=True)

    verdict = {
        "closure_is_2^n": all(out["closure"][n] == 2 ** n for n in out["closure"]),
        "bott_table_all_match": all(r["match"] for r in out["bott"]),
        "even_subalgebras": out["even"]["Cl+(2,0)"] == "M1(C)" and out["even"]["Cl+(3,0)"] == "M1(H)",
        "rotation_vs_boost": out["bivectors"] == {"(2,0)": -1.0, "(1,1)": 1.0},
        "min_reps_match": all(r["found_k"] == r["expected_k"] for r in out["reps"]),
    }
    verdict["PASS"] = all(verdict.values())
    out["verdict"] = verdict
    print("bott matches:", sum(r["match"] for r in out["bott"]), "/", len(out["bott"]))
    print("even:", out["even"])
    print("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase2_results.json").write_text(json.dumps(out, indent=2), encoding="utf-8")


if __name__ == "__main__":
    main()
