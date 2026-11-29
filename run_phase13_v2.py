"""Phase 13 re-verification: longer, colder annealing (v1 degraded a Z^3 start under VB).
    python run_phase13_v2.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402

from algebra_search.graphity import SwapGraph, anneal, measure, random_regular_edges, to_sparse, torus_edges  # noqa: E402

N, STEPS, B0, B1 = 1000, 4_000_000, 1.0, 30.0
OPT = {"VA": 75.0, "VB": 15.0}          # exact per-node optima (K6,6 / Q6), results/phase13_report.md


def run(name, edges, max_codeg, kind):
    t0 = time.time()
    g = SwapGraph(edges, N, max_codeg=max_codeg)
    start = 4 * g.c4 / N
    anneal(g, steps=STEPS, beta0=B0, beta1=B1, seed=1)
    m = measure(to_sparse(g))
    m.update({"c4_per_node_start": start, "c4_per_node_end": 4 * g.c4 / N, "optimum": OPT[kind],
              "fraction_of_optimum": 4 * g.c4 / N / OPT[kind], "max_codegree": max(g.codeg.values()),
              "seconds": round(time.time() - t0)})
    print(f"{name}: {m}", flush=True)
    return m


def main():
    rr, z3 = random_regular_edges(N, 6, seed=0), torus_edges(10)
    out = {"VA": run("VA", rr, None, "VA"), "VB": run("VB", rr, 2, "VB"),
           "VA_Z3": run("VA_Z3", z3, None, "VA"), "VB_Z3": run("VB_Z3", z3, 2, "VB")}
    out["verdict"] = {k: {"dimension": v["dimension"], "fraction_of_optimum": v["fraction_of_optimum"]}
                      for k, v in out.items()}
    print("VERDICT:", json.dumps(out["verdict"], indent=1, default=float))
    pathlib.Path("results/phase13_v2_results.json").write_text(json.dumps(out, indent=2, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
