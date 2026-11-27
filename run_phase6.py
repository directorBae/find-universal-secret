"""Phase 6 against docs/phase6_criteria.md.   python run_phase6.py

Load limits (added after the 2026-11-28 03:18 power loss, see results/phase6_report.md):
PHASE6_THREADS (default 4) caps BLAS/torch threads, the process runs at below-normal
priority, and every generation is checkpointed to results/phase6_ckpt/ so a run resumes.
"""
import os

THREADS = os.environ.get("PHASE6_THREADS", "4")
TAG = os.environ.get("PHASE6_TAG", "")          # e.g. "v2": separate log/state/results per run version
SUFFIX = f"_{TAG}" if TAG else ""
for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, THREADS)

import json
import pathlib
import time

import numpy as np

from algebra_search.core import residuals
from algebra_search.division import division_score
from algebra_search.evolve import CLAUDE_PROPOSALS, FactorCache, evaluate, run_ea, solve_factor
from algebra_search.laws import residual_fns
from algebra_search.observe import factor_features, observables, trace_functional, unit_vector
from algebra_search.core import product
from algebra_search.structure import classify

SEEDS, GENERATIONS, POP = (0, 1, 2), 25, 24
ASSOC_MAP = {"M1(R)": "R", "M1(C)": "C", "M1(H)": "H", "M2(R)": "split-H", "M1(R)+M1(R)": "split-C"}


def identify(C, gene):
    n = C.shape[0]
    if n == 1:
        return "R"
    if n == 2:
        one, t = unit_vector(C), trace_functional(C)
        e = np.eye(2)[1]
        u = e - (t @ e) * one
        u2 = product(C, u, u)
        (a, b), *_ = np.linalg.lstsq(np.stack([one, u], axis=1), u2, rcond=None)  # u^2 = a + b u
        disc = b * b + 4 * a
        return "C" if disc < -1e-9 else ("split-C" if disc > 1e-9 else "dual")
    r = residuals(C, ["associative", "alternative"])
    if r["associative"] < 1e-8:
        lab = classify(C)
        return ASSOC_MAP.get(lab, f"associative {lab}")
    if "composition" in gene.laws and n == 8:
        return {0: "O", 4: "split-O"}.get(gene.q, f"composition-8 q={gene.q}")
    if division_score(C)[0] > 1e-3:
        return "generic division"
    return f"UNCATALOGUED(n={n}, laws={sorted(gene.laws)}, der={factor_features(C)['der_dim']})"


def _limit_load():
    import torch
    torch.set_num_threads(int(THREADS))
    if os.name == "nt":
        import ctypes
        k32 = ctypes.windll.kernel32
        # 64-bit HANDLE: without these signatures the call silently failed (observed 2026-11-28)
        k32.GetCurrentProcess.restype = ctypes.c_void_p
        k32.SetPriorityClass.argtypes = [ctypes.c_void_p, ctypes.c_uint32]
        if not k32.SetPriorityClass(k32.GetCurrentProcess(), 0x4000):  # BELOW_NORMAL_PRIORITY_CLASS
            print("warning: could not lower process priority", flush=True)


def main():
    _limit_load()
    t0 = time.time()
    ck = pathlib.Path("results/phase6_ckpt")
    ck.mkdir(parents=True, exist_ok=True)
    logf = open(f"results/phase6_log{SUFFIX}.txt", "a", encoding="utf-8")

    def log(*a):
        s = " ".join(map(str, a))
        print(s, flush=True)
        logf.write(s + "\n")
        logf.flush()

    log("Claude proposals (seed population):")
    for g, why in CLAUDE_PROPOSALS:
        log(f"  {g}: {why}")
    log(f"threads={THREADS}, priority=below-normal, checkpoints in {ck}")
    cache = FactorCache(restarts=8, seed=0, path=ck / "factor_cache.pkl")
    runs = []
    for s in SEEDS:
        best, hist = run_ea(seed=s, pop_size=POP, generations=GENERATIONS, cache=cache, log=log,
                            state_path=ck / f"ea_seed{s}{SUFFIX}.pkl")
        runs.append({"seed": s, "best_fitness": best[0], "best_genome": [str(g) for g in best[1]],
                     "history": hist, "_genome": best[1]})
        log(f"seed {s} done: {best[0]:.4f} {[str(g) for g in best[1]]}  ({time.time() - t0:.0f}s)")

    top = max(r["best_fitness"] for r in runs)
    e2 = sum(abs(r["best_fitness"] - top) < 1e-9 for r in runs) >= 2

    # E3 novelty audit on every seed's best genome
    audit = []
    for r in runs:
        entry = {"seed": r["seed"], "factors": []}
        for g in r["_genome"]:
            C, f = cache.get(g)
            label = identify(C, g)
            C2 = solve_factor(g, restarts=25, seed=123)          # independent re-verification
            reverified = C2 is not None and all(
                float((fn(__import__("torch").as_tensor(C2)) ** 2).sum()) < 1e-20 for fn in residual_fns(g.laws, g.q))
            same_obs = reverified and factor_features(C2) == f
            entry["factors"].append({"gene": str(g), "label": label, "reverified": reverified,
                                     "features_reproduced": same_obs, "features": f})
        feats = [cache.get(g)[1] for g in r["_genome"]]
        entry["observables"] = observables(feats)
        audit.append(entry)
        log(f"audit seed {r['seed']}: {[(x['gene'], x['label'], x['reverified']) for x in entry['factors']]}")
        log(f"   observables: {entry['observables']}")

    novel = [x for a in audit if abs(next(r for r in runs if r["seed"] == a["seed"])["best_fitness"] - top) < 1e-9
             for x in a["factors"] if x["label"].startswith("UNCATALOGUED") and x["reverified"]]
    verdict = {"E1_dictionary_controls": "see tests/test_observe.py (8 passed before the run)",
               "E2_reproducible": bool(e2), "E3_all_factors_audited": True,
               "discovery": bool(novel), "top_fitness": top,
               "prediction_confirmed_dixon": None}
    best_labels = [sorted(x["label"] for x in a["factors"]) for a in audit]
    verdict["prediction_confirmed_dixon"] = any(l == ["C", "H", "O"] for l in best_labels)
    for r in runs:
        r.pop("_genome")
    out = {"settings": {"seeds": SEEDS, "generations": GENERATIONS, "pop": POP},
           "runs": runs, "audit": audit, "novel_candidates": novel, "verdict": verdict,
           "factors_evaluated": len(cache.store), "seconds": time.time() - t0}
    log("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path(f"results/phase6_results{SUFFIX}.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
