"""Phase 15: causal cone and gravity-like response of entanglement geometry (docs/phase15_criteria.md).
    python run_phase15.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402

import numpy as np  # noqa: E402

from algebra_search.emergent_gravity import (deficit_angles, distances_from, ground_correlation,  # noqa: E402
                                             lattice_hamiltonian, quench_arrival_times, weighted_mi_graph)


def r2(x, y):
    a, b = np.polyfit(x, y, 1)
    res = y - (a * x + b)
    return float(1 - res.var() / y.var()), float(a)


def main():
    out, rng = {}, np.random.default_rng(0)

    # ---- L1, L2: causal cone (L = 30)
    arrival, H0, G, centre = quench_arrival_times(L=30)
    N = len(arrival)
    perm = rng.permutation(N)
    inv = np.argsort(perm)
    d = distances_from(weighted_mi_graph(G, perm=perm), inv[centre])[inv]   # back to original labels
    ok = ~np.isnan(arrival) & (d > 0)
    R2, slope = r2(d[ok], arrival[ok])
    bins = np.quantile(d[ok], np.linspace(0, 1, 11))
    spreads = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = ok & (d >= lo) & (d <= hi)
        if sel.sum() > 3:
            spreads.append(arrival[sel].std() / arrival[sel].mean())
    out["L"] = {"reached_fraction": float(ok.mean()), "R2": R2, "slope_time_per_distance": slope,
                "median_relative_spread": float(np.median(spreads))}
    print("L:", out["L"], flush=True)

    # ---- G1-G3: deficit angle vs energy (L = 40)
    L, R = 40, 2
    H0, centre, mass = lattice_hamiltonian(L)
    C0 = ground_correlation(H0)
    E0 = float(np.linalg.eigvalsh(H0)[: L * L // 2].sum()) if False else float(np.sum(np.linalg.eigvalsh(H0).clip(max=0)))
    perm = rng.permutation(L * L)
    inv = np.argsort(perm)
    d_flat = distances_from(weighted_mi_graph(C0, perm=perm), inv[centre])[inv]
    xs = np.arange(L * L) // L
    ys = np.arange(L * L) % L
    c = L // 2
    lat = np.sqrt(np.minimum(abs(xs - c), L - abs(xs - c)) ** 2 + np.minimum(abs(ys - c), L - abs(ys - c)) ** 2)
    R_ent = float(d_flat[np.isclose(lat, R)].mean())
    radii = np.array([3, 4, 5]) * R_ent
    rows = []
    for V0 in (-0.4, -0.2, -0.1, 0.1, 0.2, 0.4):
        Hp, _, _ = lattice_hamiltonian(L, V0=V0, R=R)
        Cp = ground_correlation(Hp)
        dE = float(np.sum(np.linalg.eigvalsh(Hp).clip(max=0))) - E0
        d_p = distances_from(weighted_mi_graph(Cp, perm=perm), inv[centre])[inv]
        dl = deficit_angles(d_flat, d_p, radii)
        rows.append({"V0": V0, "dE": dE, "deficit_3R_4R_5R": dl.tolist(), "deficit_mean": float(dl.mean())})
        print(rows[-1], flush=True)
    small = [r for r in rows if abs(r["V0"]) <= 0.2]
    x = np.array([r["dE"] for r in small])
    y = np.array([r["deficit_mean"] for r in small])
    R2g, k = r2(x, y) if y.var() > 0 else (0.0, 0.0)
    sign_same = bool(np.all(np.sign(x) == np.sign(y)))
    conical = [float(np.ptp(r["deficit_3R_4R_5R"]) / max(abs(r["deficit_mean"]), 1e-300)) for r in rows]
    out["G"] = {"R_ent": R_ent, "rows": rows, "G1_R2": R2g, "slope_deficit_per_energy": k,
                "G2_same_sign_as_gravity": sign_same, "G3_relative_variation": conical}
    out["verdict"] = {
        "L1_finite_speed": out["L"]["R2"] >= 0.9 and out["L"]["slope_time_per_distance"] > 0,
        "L2_isotropic": out["L"]["median_relative_spread"] <= 0.15,
        "G1_linear_response": R2g >= 0.95,
        "G2_sign": "gravity-like (positive energy -> positive deficit)" if sign_same else "not gravity-like / mixed",
        "G3_conical": bool(max(conical) <= 0.20),
    }
    print("VERDICT:", json.dumps(out["verdict"], indent=1))
    pathlib.Path("results/phase15_results.json").write_text(json.dumps(out, indent=2, default=float), encoding="utf-8")


if __name__ == "__main__":
    main()
