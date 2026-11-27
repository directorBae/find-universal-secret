"""Phase 4 against docs/phase45_criteria.md.   python run_phase4.py"""
import json
import pathlib
from math import comb

from algebra_search.spacetime import bivector_census, lorentz_readout, rotor_check, three_plus_one_filter


def main():
    out, ok = {"census": [], "lorentz": [], "filters": None}, {}
    for n in range(0, 7):
        for q in range(0, n + 1):
            p = n - q
            c = bivector_census(p, q)
            exp = {"rotation": comb(p, 2) + comb(q, 2), "boost": p * q, "other": 0}
            out["census"].append({"p": p, "q": q, **c, "match": c == exp})
            if n >= 3:
                r = lorentz_readout(p, q)
                good = (r["dim"] == n * (n - 1) // 2 and r["closed"] and r["preserves_eta"]
                        and (r["killing_neg"], r["killing_pos"]) == (exp["rotation"], exp["boost"]))
                out["lorentz"].append({"p": p, "q": q, **r, "match": good})
    ok["P4.1"] = all(r["match"] for r in out["census"])
    ok["P4.2"] = all(r["match"] for r in out["lorentz"])
    out["rotor"] = rotor_check(1, 3, trials=10)
    ok["P4.3"] = out["rotor"]["max_error"] < 1e-8
    out["filters"] = three_plus_one_filter(6)
    passing = sorted((r["n_plus"], r["n_minus"]) for r in out["filters"] if r["all"])
    out["filters_passing"] = passing
    ok["P4.4"] = passing == [(1, 3), (3, 1)]
    ok["PASS"] = all(ok.values())
    out["verdict"] = ok
    print("census matches", sum(r["match"] for r in out["census"]), "/", len(out["census"]))
    print("lorentz matches", sum(r["match"] for r in out["lorentz"]), "/", len(out["lorentz"]))
    print("so(1,3):", next(r for r in out["lorentz"] if (r["p"], r["q"]) == (1, 3)))
    print("rotor:", out["rotor"])
    for r in out["filters"]:
        if r["F1"]:
            print(f"  ({r['n_plus']},{r['n_minus']}) F1 n_space={r['n_space']} F2={r['F2']} F3={r['F3']}")
    print("passing all filters:", passing)
    print("VERDICT:", json.dumps(ok, indent=1))
    pathlib.Path("results/phase4_results.json").write_text(json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
