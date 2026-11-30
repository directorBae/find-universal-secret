"""Phase 16 (redesigned, see criteria correction): first law of entanglement for low-lying
excited states of a critical chain, delta S = pi l^2 dE / (3 v N).
    python run_phase16.py
"""
import os

for var in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS"):
    os.environ.setdefault(var, "4")

import json  # noqa: E402
import pathlib  # noqa: E402

import numpy as np  # noqa: E402

N, V = 1202, 2.0
ELLS = (30, 60, 120, 240)


def entropy(CA):
    nu = np.clip(np.linalg.eigvalsh(CA), 1e-15, 1 - 1e-15)
    return float(-(nu * np.log(nu) + (1 - nu) * np.log(1 - nu)).sum())


def critical_corr(occ_n, ell):
    """C_xy = (1/N) sum_occ exp(i k (x-y)) on an interval of length ell (translation invariant)."""
    k = 2 * np.pi * np.asarray(occ_n) / N
    d = np.arange(ell)[:, None] - np.arange(ell)[None, :]
    return np.exp(1j * k[:, None, None] * d[None]).sum(0) / N


def critical_rows():
    nF = (N // 2 - 1) // 2                        # 601 particles: n = -300 .. 300
    gs = list(range(-nF, nF + 1))
    eps = lambda n: -2 * np.cos(2 * np.pi * n / N)
    rows = []
    for ell in ELLS:
        S0 = entropy(critical_corr(gs, ell))
        for j in (1, 2, 3):
            exc = gs[:-1] + [nF + j]
            dE = eps(nF + j) - eps(nF)
            dS = entropy(critical_corr(exc, ell)) - S0
            pred = np.pi * ell ** 2 * dE / (3 * V * N)
            rows.append({"model": "critical", "ell": ell, "j": j, "dE": dE, "dS": dS, "dS_pred": pred,
                         "ratio": dS / pred})
            print(rows[-1], flush=True)
    return rows


def gapped_rows(m=0.5):
    H = np.zeros((N, N))
    for i in range(N):
        H[i, (i + 1) % N] = H[(i + 1) % N, i] = -1.0
        H[i, i] = m * (-1) ** i
    E, U = np.linalg.eigh(H)
    p = N // 2
    occ0, occ1 = U[:, :p], np.hstack([U[:, : p - 1], U[:, p: p + 1]])
    dE = E[p] - E[p - 1]
    rows = []
    for ell in ELLS:
        a = N // 2 - ell // 2
        sl = slice(a, a + ell)
        dS = entropy((occ1 @ occ1.T)[sl, sl]) - entropy((occ0 @ occ0.T)[sl, sl])
        pred = np.pi * ell ** 2 * dE / (3 * V * N)
        rows.append({"model": "gapped", "ell": ell, "j": 1, "dE": float(dE), "dS": dS, "dS_pred": float(pred),
                     "ratio": float(dS / pred)})
        print(rows[-1], flush=True)
    return rows


def main():
    rows = critical_rows() + gapped_rows()
    crit = lambda ell: [r for r in rows if r["model"] == "critical" and r["ell"] == ell]
    verdict = {
        "F1_critical_first_law": all(abs(r["ratio"] - 1) <= 0.15 for ell in (30, 60) for r in crit(ell)),
        "F2_ratio_j1_vs_ell": {ell: crit(ell)[0]["ratio"] for ell in ELLS},
        "F3_gapped_breaks": all(abs(r["ratio"] - 1) > 0.3 for r in rows if r["model"] == "gapped"),
    }
    print("VERDICT:", json.dumps(verdict, indent=1))
    pathlib.Path("results/phase16_results.json").write_text(json.dumps({"rows": rows, "verdict": verdict}, indent=2),
                                                           encoding="utf-8")


if __name__ == "__main__":
    main()
