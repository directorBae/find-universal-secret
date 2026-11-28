"""Phase 7: non-circular dimension readouts on A = C (x) H (x) O (docs/phase7_criteria.md).

Factors are the reference tables, which Phase 6c's winners were verified isomorphic to
(R1, R2 are basis-free; R3 uses the Cayley-Dickson product basis).
    python run_phase7.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402

import numpy as np  # noqa: E402

from algebra_search.core import left_mult_matrix, reference  # noqa: E402
from algebra_search.readout import (generator_graph, r1_spectral, r2_orbit, r3_entanglement,  # noqa: E402
                                    su2_generators, su3_generators, tensor_generators, u1_generators)

AGREE = 0.5


def kron_all(ms):
    out = ms[0]
    for m in ms[1:]:
        out = np.kron(out, m)
    return out


def main():
    C, H, O = reference("C"), reference("H"), reference("O")
    sym = {"u(1) on C": u1_generators(C), "su(2) on H": su2_generators(H), "su(3) on O": su3_generators(O)}

    r1 = {name: r1_spectral(T) for name, T in sym.items()}
    for name, r in r1.items():
        print(f"R1 {name}: {r}", flush=True)
    R1 = sum(r["R1"] for r in r1.values())

    r2_parts = {name: r2_orbit(T) for name, T in sym.items()}
    R2 = r2_orbit(tensor_generators(list(sym.values())))
    print(f"R2 per factor {r2_parts}; whole A (generic vector of the 64-dim tensor product): {R2}", flush=True)

    I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
    gen = [kron_all([left_mult_matrix(C, np.eye(2)[1]), I4, I8])]
    gen += [kron_all([I2, left_mult_matrix(H, np.eye(4)[a]), I8]) for a in (1, 2)]
    gen += [kron_all([I2, I4, left_mult_matrix(O, np.eye(8)[a])]) for a in (1, 2, 4)]
    G = generator_graph(gen)
    deg = np.asarray(G.sum(axis=1)).ravel()
    r3 = r3_entanglement(G)
    r3["degree"] = sorted(set(deg.astype(int).tolist()))
    print(f"R3: {r3}", flush=True)

    values = {"R1": R1, "R2": float(R2), "R3": r3["R3"]}
    defined = all(v is not None for v in values.values())
    agree = defined and (max(values.values()) - min(values.values()) <= AGREE)
    fours = [k for k, v in values.items() if v is not None and abs(v - 4) <= AGREE]
    fours += [f"R1[{n}]" for n, r in r1.items() if abs(r["R1"] - 4) <= AGREE]
    verdict = {
        "values": values,
        "all_defined": defined,
        "agreement": bool(agree),
        "conclusion": (f"dimension determined = {np.mean(list(values.values())):.2f}" if agree
                       else "undetermined: the readouts do not agree on a dimension for this structure"),
        "single_readouts_near_4_(not_a_derivation)": fours,
    }
    print("VERDICT:", json.dumps(verdict, indent=1, default=float))
    out = {"R1": r1, "R1_total": R1, "R2_per_factor": r2_parts, "R2_whole": R2, "R3": r3, "verdict": verdict}
    pathlib.Path("results/phase7_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
