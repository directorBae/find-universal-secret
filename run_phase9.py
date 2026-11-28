"""Phase 9: spectral selection of locality (docs/phase9_criteria.md incl. the correction).
    python run_phase9.py   (~10-15 min, 4 threads)
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402
import time  # noqa: E402
import warnings  # noqa: E402

import numpy as np  # noqa: E402

from algebra_search.core import left_mult_matrix, reference  # noqa: E402
from algebra_search.readout import su2_generators, su3_generators  # noqa: E402
from algebra_search.spectral_locality import (LocalitySearch, analyse, complexify, counting_free_dimension,  # noqa: E402
                                              jacobian_free_dimension, n_distinct, normalise_spectrum,
                                              pauli_basis, random_chain_hamiltonian)

warnings.filterwarnings("ignore", category=UserWarning)
N = 5


def h_alg_spectrum():
    C, H, O = reference("C"), reference("H"), reference("O")
    I2, I4, I8 = np.eye(2), np.eye(4), np.eye(8)
    J = np.kron(np.kron(left_mult_matrix(C, np.eye(2)[1]), I4), I8)
    su2 = [np.kron(np.kron(I2, T), I8) for T in su2_generators(H)]
    su3 = [np.kron(np.kron(I2, I4), S) for S in su3_generators(O)]
    Cas = -sum(T @ T for T in su2) - sum(S @ S for S in su3)
    assert all(np.allclose(J @ X, X @ J) for X in su2 + su3)       # symmetry commutes with J
    (Hc,) = complexify(J, [Cas])
    assert np.allclose(Hc, Hc.conj().T, atol=1e-10)
    return np.linalg.eigvalsh(Hc)


def main():
    t0 = time.time()
    S = LocalitySearch(N)
    rng = np.random.default_rng(1)
    G = rng.normal(size=(32, 32)) + 1j * rng.normal(size=(32, 32))
    P, sup = pauli_basis(N)
    Z1 = next(M for M, s in zip(P, sup) if s == (0,) and np.allclose(M, np.kron(np.diag([1, -1]), np.eye(16))))
    Z2 = np.kron(np.kron(np.eye(2), np.diag([1, -1])), np.eye(8))
    cases = {
        "P1_random_2local_chain": (np.linalg.eigvalsh(random_chain_hamiltonian(N, 0)), 4),
        "P2_GUE": (np.linalg.eigvalsh((G + G.conj().T) / 2), 6),
        "P3_degenerate_Z1+0.5Z2": (np.linalg.eigvalsh(Z1 + 0.5 * Z2), 4),
        "TARGET_H_alg": (h_alg_spectrum(), 8),
    }
    out = {}
    for name, (E, restarts) in cases.items():
        E = normalise_spectrum(E)
        nd = n_distinct(E)
        res = S.run(E, restarts=restarts, seed=0)
        a = analyse(S, res)
        a["n_distinct_eigenvalues"] = nd
        a["counting_free_dimension_lower_bound"] = counting_free_dimension(N, nd)
        if a["exists"]:
            best_c = min(res, key=lambda t: t[0])[1]
            a["jacobian_free_dimension"] = jacobian_free_dimension(S, best_c)
        a["unique_by_counting"] = a["counting_free_dimension_lower_bound"] <= 0
        a["losses"] = sorted(l for l, _ in res)
        out[name] = a
        print(f"{name}: distinct eigenvalues {nd}; exists={a['exists']} best_loss={a['best_loss']:.2e}; "
              f"free-dim lower bound {a['counting_free_dimension_lower_bound']}; "
              f"jacobian free dim {a.get('jacobian_free_dimension')}; graph classes {a.get('n_graph_classes')} "
              f"degrees {a.get('degree_sequences')}  ({time.time() - t0:.0f}s)", flush=True)

    tgt = out["TARGET_H_alg"]
    verdict = {
        "P1_exists_nonunique": out["P1_random_2local_chain"]["exists"]
        and not out["P1_random_2local_chain"]["unique_by_counting"],
        "P2_no_local_structure": not out["P2_GUE"]["exists"] and out["P2_GUE"]["best_loss"] > 1e-3,
        "P3_exists_nonunique": out["P3_degenerate_Z1+0.5Z2"]["exists"]
        and not out["P3_degenerate_Z1+0.5Z2"]["unique_by_counting"],
        "target_exists": tgt["exists"],
        "target_unique": bool(tgt["unique_by_counting"]),
        "conclusion": ("spectrum selects locality" if tgt["exists"] and tgt["unique_by_counting"] else
                       "spectrum does NOT select locality at the algebra's size (5 qubits)"),
    }
    out["verdict"] = verdict
    print("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase9_results.json").write_text(
        json.dumps(out, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)), encoding="utf-8")


if __name__ == "__main__":
    main()
