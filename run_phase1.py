"""Phase 1: which dimensions do the laws allow, and what is found there?

Sweeps n = 1..MAX_N for three law sets, records whether a solution exists,
and profiles each solution. Writes results/phase1_results.json.

    python run_phase1.py            # n = 1..8, ~ a few minutes on CPU
    python run_phase1.py --max-n 9 --restarts 40
"""
import argparse
import json
import pathlib

import numpy as np

from algebra_search.classify import profile
from algebra_search.search import search

LAW_SETS = {
    "comm+assoc+composition": ["commutative", "associative", "composition"],
    "assoc+composition": ["associative", "composition"],
    "composition": ["composition"],
}

# What theory says (Frobenius 1878, Hurwitz 1898). Used only to score.
KNOWN = {
    "comm+assoc+composition": {1, 2},
    "assoc+composition": {1, 2, 4},
    "composition": {1, 2, 4, 8},
}


def jsonable(o):
    if isinstance(o, (np.floating, np.integer)):
        return o.item()
    if isinstance(o, np.bool_):
        return bool(o)
    raise TypeError(type(o))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--max-n", type=int, default=8)
    ap.add_argument("--restarts", type=int, default=25)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    out = {"settings": vars(args), "runs": []}
    for name, laws in LAW_SETS.items():
        found = set()
        for n in range(1, args.max_n + 1):
            r = search(n, laws, restarts=args.restarts, seed=args.seed, stop_after=1)
            prof = profile(r.solutions[0]) if r.solutions else None
            if r.solved:
                found.add(n)
            row = {"law_set": name, "n": n, "solved": r.solved, "best_loss": r.best_loss,
                   "restarts_used": r.restarts, "seconds": round(r.seconds, 2), "profile": prof}
            out["runs"].append(row)
            tag = prof["isomorphic_to"] if prof and "isomorphic_to" in prof else ("R" if r.solved else "-")
            print(f"{name:24s} n={n}  {'FOUND' if r.solved else 'none ':5s}  "
                  f"best={r.best_loss:9.2e}  restarts={r.restarts:3d}  {r.seconds:6.1f}s  {tag}",
                  flush=True)
        out.setdefault("summary", {})[name] = {
            "dimensions_found": sorted(found),
            "theory": sorted(KNOWN[name]) if args.max_n >= 8 else None,
            "matches_theory": found == {d for d in KNOWN[name] if d <= args.max_n},
        }
        print(f"  -> dimensions found: {sorted(found)}   theory: {sorted(KNOWN[name])}\n", flush=True)

    path = pathlib.Path("results/phase1_results.json")
    path.parent.mkdir(exist_ok=True)
    path.write_text(json.dumps(out, indent=2, default=jsonable), encoding="utf-8")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
