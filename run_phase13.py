"""Phase 13: does an algebra-derived energy principle select locality? (docs/phase13_criteria.md)
    python run_phase13.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402

from algebra_search.graphity import SwapGraph, anneal, measure, random_regular_edges, to_sparse, torus_edges  # noqa: E402

N, STEPS = 1000, 400_000


def run(name, edges, reward, max_codeg, seed=0):
    t0 = time.time()
    g = SwapGraph(edges, N, max_codeg=max_codeg)
    c4_start = g.c4
    if reward or name == "V0":
        anneal(g, steps=STEPS if reward else 0, seed=seed, reward=reward)
    m = measure(to_sparse(g))
    m.update({"c4_start": c4_start, "c4_end": g.c4, "c4_per_node": g.c4 * 4 / N,
              "max_codegree": max(g.codeg.values()), "seconds": round(time.time() - t0)})
    print(f"{name}: {m}", flush=True)
    return m


def main():
    rr, z3 = random_regular_edges(N, 6, seed=0), torus_edges(10)
    out = {
        "V0_random_regular": run("V0", rr, reward=False, max_codeg=None),
        "VA_max_C4": run("VA", rr, reward=True, max_codeg=None),
        "VB_max_C4_codeg_le_2": run("VB", rr, reward=True, max_codeg=2),
        "VA_from_Z3": run("VA_Z3", z3, reward=True, max_codeg=None),
        "VB_from_Z3": run("VB_Z3", z3, reward=True, max_codeg=2),
    }
    verdict = {
        "VA_crumples_or_undefined": out["VA_max_C4"]["dimension"] is None,
        "VA_from_Z3_undefined": out["VA_from_Z3"]["dimension"] is None,
        "VB_dimension": out["VB_max_C4_codeg_le_2"]["dimension"],
        "VB_from_Z3_dimension": out["VB_from_Z3"]["dimension"],
        "conclusion": None,
    }
    algebra_only = verdict["VA_crumples_or_undefined"] and verdict["VA_from_Z3_undefined"]
    verdict["conclusion"] = ("algebra-derived energy principle alone does not produce a finite-dimensional geometry"
                             if algebra_only else "algebra-derived energy principle produces a geometry")
    out["verdict"] = verdict
    print("VERDICT:", json.dumps(verdict, indent=1, default=float))
    pathlib.Path("results/phase13_results.json").write_text(json.dumps(out, indent=2, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
