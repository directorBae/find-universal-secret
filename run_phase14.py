"""Phase 14: stability principle - history independence + manifold-likeness (docs/phase14_criteria.md).
    python run_phase14.py      (~40 min; each run is saved as it finishes, so a restart resumes)
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402

from algebra_search.graphity import SwapGraph, anneal, measure, random_regular_edges, to_sparse, torus_edges  # noqa: E402

N, STEPS = 1000, 3_000_000
BETAS = [0.0, 0.05, 0.15, 0.3, 0.6, 1.2]
EXT_BETAS = [2.0, 3.0, 5.0, 8.0, 12.0]   # post-hoc extension (VA only), see criteria "정정·확장"
MODELS = {"VA": None, "VB": 2}
PATH = pathlib.Path("results/phase14_runs.json")


def one(model, beta, start):
    edges = random_regular_edges(N, 6, seed=0) if start == "random" else torus_edges(10)
    g = SwapGraph(edges, N, max_codeg=MODELS[model])
    t0 = time.time()
    anneal(g, steps=STEPS, beta0=beta, beta1=beta, seed=2)
    m = measure(to_sparse(g))
    m.update({"c4_per_node": 4 * g.c4 / N, "seconds": round(time.time() - t0)})
    return m


def judge(a, b):
    defined = a["dimension"] is not None and b["dimension"] is not None
    c4_close = abs(a["c4_per_node"] - b["c4_per_node"]) <= 0.10 * max(a["c4_per_node"], b["c4_per_node"], 1e-9)
    out = {"defined": defined, "c4_history_independent": bool(c4_close)}
    if defined:
        out["dim_history_independent"] = abs(a["dimension"] - b["dimension"]) <= 0.3
        out["manifold_like"] = abs(a["H"] - a["S"]) <= 0.3 and abs(b["H"] - b["S"]) <= 0.3
        out["stable_geometry"] = bool(c4_close and out["dim_history_independent"] and out["manifold_like"])
        out["dimension"] = (a["dimension"] + b["dimension"]) / 2
    else:
        out["stable_geometry"] = False
    return out


def main():
    runs = json.loads(PATH.read_text(encoding="utf-8")) if PATH.exists() else {}
    plan = [(m, b) for m in MODELS for b in BETAS] + [("VA", b) for b in EXT_BETAS]
    for model, beta in plan:
            for start in ("random", "Z3"):
                key = f"{model}|{beta}|{start}"
                if key in runs:
                    continue
                runs[key] = one(model, beta, start)
                print(f"{key}: {runs[key]}", flush=True)
                PATH.write_text(json.dumps(runs, indent=1, default=float), encoding="utf-8")
    table, stable = {}, []
    for model, beta in plan:
            j = judge(runs[f"{model}|{beta}|random"], runs[f"{model}|{beta}|Z3"])
            table[f"{model}|{beta}"] = j
            if j["stable_geometry"]:
                stable.append((model, beta, j["dimension"]))
    dims = [d for m, b, d in stable if m == "VA"]
    verdict = {"judgements": table, "stable_points": stable,
               "VA_selects_dimension": bool(dims) and max(dims) - min(dims) <= 0.5,
               "VA_selected_value": (sum(dims) / len(dims)) if dims else None}
    print("VERDICT:", json.dumps(verdict, indent=1, default=float))
    pathlib.Path("results/phase14_results.json").write_text(json.dumps({"runs": runs, "verdict": verdict},
                                                                       indent=2, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
