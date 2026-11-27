"""Phase 5 against docs/phase45_criteria.md.   python run_phase5.py"""
import json
import pathlib

import numpy as np

from algebra_search.physics import dirac_dispersion_error, min_complex_rep_dim, optimise_game

EXPECTED_K = {(1, 3): 4, (3, 1): 4, (3, 0): 2, (2, 0): 2, (4, 1): 4, (1, 0): 1}


def main():
    out, ok = {}, {}
    c = optimise_game(real=False, restarts=30, seed=0)
    r = optimise_game(real=True, restarts=30, seed=0)
    out["P5a"] = {"complex_best": c, "real_best": r, "six_root_two": 6 * np.sqrt(2), "paper_real_bound": 7.6605}
    ok["P5a"] = c >= 6 * np.sqrt(2) - 1e-3 and r <= 7.6605 + 1e-3 and c - r > 0.5
    print("P5a:", out["P5a"], flush=True)

    out["P5b"], G13 = {}, None
    for (p, q), k_exp in EXPECTED_K.items():
        k, G = min_complex_rep_dim(p, q, kmax=6)
        out["P5b"][f"({p},{q})"] = {"found_k": k, "expected_k": k_exp}
        if (p, q) == (1, 3):
            G13 = G
        print(f"P5b Cl({p},{q}): min complex k = {k} (expected {k_exp})", flush=True)
    ok["P5b"] = all(v["found_k"] == v["expected_k"] for v in out["P5b"].values())

    err = dirac_dispersion_error(G13)
    out["P5c"] = {"max_error": err}
    ok["P5c"] = err < 1e-8
    print("P5c dispersion error:", err)
    ok["PASS"] = all(ok.values())
    out["verdict"] = ok
    print("VERDICT:", json.dumps(ok, indent=1))
    pathlib.Path("results/phase5_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
