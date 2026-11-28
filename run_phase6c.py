"""Phase 6c: Phase 6 with every 4D-presupposing ingredient removed (docs/phase6c_criteria.md).

Score = complex QM + su(3) + su(2) - Occam, on role-free tensor products.
Spacetime dimension is an *output*: reported as undetermined unless a non-circular
readout exists. Same load limits and checkpointing as run_phase6.py.
    python run_phase6c.py
"""
import os

os.environ.setdefault("PHASE6_TAG", "6c")
import run_phase6 as base  # noqa: E402  (sets thread caps before torch is imported)

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402

import torch  # noqa: E402

from algebra_search.evolve import FactorCache, crossover_roleless, run_ea, solve_factor  # noqa: E402
from algebra_search.laws import residual_fns  # noqa: E402
from algebra_search.observe import factor_features, noncircular_fitness, noncircular_observables  # noqa: E402

SEEDS, GENERATIONS, POP = (0, 1, 2), 25, 24


def main():
    base._limit_load()
    t0 = time.time()
    ck = pathlib.Path("results/phase6_ckpt")
    logf = open("results/phase6c_log.txt", "a", encoding="utf-8")

    def log(*a):
        s = " ".join(map(str, a))
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    log("Phase 6c: score = N1 complex QM + N2 su(3) + N3 su(2) - Occam; no spacetime roles")
    cache = FactorCache(restarts=8, seed=0, path=ck / "factor_cache.pkl")
    runs = []
    for s in SEEDS:
        best, hist = run_ea(seed=s, pop_size=POP, generations=GENERATIONS, cache=cache, log=log,
                            state_path=ck / f"ea_seed{s}_6c.pkl",
                            fitness_fn=noncircular_fitness, crossover_fn=crossover_roleless)
        runs.append({"seed": s, "best_fitness": best[0], "best_genome": [str(g) for g in best[1]],
                     "history": hist, "_genome": best[1]})
        log(f"seed {s} done: {best[0]:.4f} {[str(g) for g in best[1]]}  ({time.time() - t0:.0f}s)")

    top = max(r["best_fitness"] for r in runs)
    c2 = sum(abs(r["best_fitness"] - top) < 1e-9 for r in runs) >= 2

    audit = []
    for r in runs:
        entry = {"seed": r["seed"], "factors": []}
        for g in r["_genome"]:
            C, f = cache.get(g)
            C2 = solve_factor(g, restarts=25, seed=123)
            rever = C2 is not None and all(float((fn(torch.as_tensor(C2)) ** 2).sum()) < 1e-20
                                           for fn in residual_fns(g.laws, g.q))
            sig = f["herm2_signature"]
            entry["factors"].append({
                "gene": str(g), "label": base.identify(C, g), "reverified": rever,
                "features_reproduced": rever and factor_features(C2) == f,
                "N": {k: f[k] for k in ("complex_centre", "su3", "su2")},
                # EXCLUDED dictionary (4D-derived), reference only - never used in the score:
                "reference_only_Herm2_D": (sig[0] + sig[1]) if sig and min(sig) == 1 else None,
            })
        feats = [cache.get(g)[1] for g in r["_genome"]]
        entry["noncircular_observables"] = noncircular_observables(feats)
        entry["spacetime_dimension_noncircular"] = "undetermined: no non-circular algebra->spacetime readout"
        audit.append(entry)
        log(f"audit seed {r['seed']}: " + ", ".join(
            f"{x['label']} (Herm2 ref D={x['reference_only_Herm2_D']}, reverified={x['reverified']})"
            for x in entry["factors"]))
        log(f"   {entry['noncircular_observables']}")

    labels = [sorted(x["label"] for x in a["factors"]) for a in audit]
    ref_dims = sorted({x["reference_only_Herm2_D"] for a in audit for x in a["factors"]
                       if x["reference_only_Herm2_D"]})
    verdict = {
        "C1_no_excluded_ingredient": "tests/test_noncircular.py",
        "C2_reproducible": bool(c2),
        "C3_all_factors_audited_and_reverified": all(x["reverified"] for a in audit for x in a["factors"]),
        "top_fitness": top,
        "prediction1_best_is_CxHxO": any(l == ["C", "H", "O"] for l in labels),
        "prediction2_dimension_undetermined": True,
        "reference_only_Herm2_dimensions_among_best_factors": ref_dims,
    }
    for r in runs:
        r.pop("_genome")
    out = {"runs": runs, "audit": audit, "verdict": verdict, "seconds": time.time() - t0}
    log("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase6c_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
