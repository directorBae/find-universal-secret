"""Phase 3: coordinate-free dimension estimators vs pre-registered criteria.

Criteria and sizes: docs/phase3_criteria.md (fixed before this script ran).
    python run_phase3.py
"""
import json
import pathlib
import time

import numpy as np

from algebra_search.benchmarks import (fermion_insulator_correlation, fuzzy_sphere_laplacian_spectrum,
                                       knn_graph, mutual_information, random_regular, sprinkle_diamond,
                                       torus_lattice)
from algebra_search.dimension import (central_nodes, hausdorff_dim, heat_trace_dim, laplacian_spectrum,
                                      local_hausdorff_slopes, myrheim_meyer, ordering_fraction,
                                      spectral_dim, weyl_dim)

# fitting windows (method parameters, chosen before running)
C1 = {1: dict(L=400, r=(2, 50), t=(10, 1000), k=(5, 60), nk=60),
      2: dict(L=60, r=(2, 12), t=(10, 150), k=(10, 300), nk=300),
      3: dict(L=30, r=(2, 6), t=(10, 60), k=(10, 300), nk=300)}
C4 = {1: dict(shape=(300,), r=(2, 30), t=(10, 300)),
      2: dict(shape=(30, 30), r=(2, 7), t=(5, 40))}


def log(*a):
    print(*a, flush=True)


def main():
    out, ok = {}, {}
    t0 = time.time()

    # C1 lattices
    out["C1"] = {}
    for d, c in C1.items():
        A = torus_lattice(d, c["L"])
        est = {"H": hausdorff_dim(A, c["r"], sources=10),
               "S": spectral_dim(A, c["t"], sources=10),
               "W": weyl_dim(laplacian_spectrum(A, c["nk"]), c["k"])}
        out["C1"][d] = est
        log(f"C1 Z^{d}: {est}  ({time.time() - t0:.0f}s)")
    ok["C1"] = all(abs(v - d) <= 0.2 for d, e in out["C1"].items() for v in e.values())

    # C2 fuzzy sphere
    w = fuzzy_sphere_laplacian_spectrum(30)
    out["C2"] = {"W": weyl_dim(w, (10, 400)), "K": heat_trace_dim(w[w > 1e-9], (1 / 240, 0.1))}
    log("C2 fuzzy sphere:", out["C2"])
    ok["C2"] = all(abs(v - 2) <= 0.2 for v in out["C2"].values())

    # C3 causal sets
    out["C3"] = {}
    for d in (2, 3, 4):
        ests = [myrheim_meyer(ordering_fraction(sprinkle_diamond(d, 3000, seed=s))) for s in range(5)]
        out["C3"][d] = {"MM_mean": float(np.mean(ests)), "MM_all": ests}
        log(f"C3 causal set d={d}: MM = {np.mean(ests):.3f}  ({time.time() - t0:.0f}s)")
    ok["C3"] = all(abs(v["MM_mean"] - d) <= 0.2 for d, v in out["C3"].items())

    # C4 entanglement geometry with shuffled labels
    out["C4"] = {}
    rng = np.random.default_rng(0)
    for d, c in C4.items():
        Cm = fermion_insulator_correlation(c["shape"])
        perm = rng.permutation(Cm.shape[0])
        Cm = Cm[np.ix_(perm, perm)]                      # labels shuffled: no lattice info left
        A = knn_graph(mutual_information(Cm), k=4)
        nodes = central_nodes(A, 10)
        est = {"H": hausdorff_dim(A, c["r"], nodes=nodes), "S": spectral_dim(A, c["t"], nodes=nodes)}
        out["C4"][d] = est
        log(f"C4 MI-graph d={d}: {est}  ({time.time() - t0:.0f}s)")
    ok["C4"] = all(abs(v - d) <= 0.3 for d, e in out["C4"].items() for v in e.values())

    # C5 control
    A = random_regular(4096, 3)
    s1, s2 = local_hausdorff_slopes(A, [(1, 3), (3, 6)], sources=10)
    out["C5"] = {"window_1_3": s1, "window_3_6": s2, "difference": s2 - s1}
    log("C5 random 3-regular:", out["C5"])
    ok["C5"] = abs(s2 - s1) > 1.0

    ok["PASS"] = all(ok.values())
    out["verdict"] = ok
    log("VERDICT:", json.dumps(ok, indent=1))
    pathlib.Path("results/phase3_results.json").write_text(json.dumps(out, indent=2, default=float),
                                                          encoding="utf-8")


if __name__ == "__main__":
    main()
