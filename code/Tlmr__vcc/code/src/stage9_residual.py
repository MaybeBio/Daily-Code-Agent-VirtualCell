"""
Stage 9 -- is there anything left outside the programs, and is it reproducible?

Stage 1c: a k-component basis raises replicate correlation and LOWERS replicate
discrimination, so the perturbation's identity lives outside the first
components. Stage 5 predicts exactly k=10 coefficients, which means its
prediction lives entirely inside that subspace -- by construction it cannot
recover identity from the residual. Stage 8 closed magnitude. What is left is
direction, and the direction question is precisely: how much of the residual is
signal rather than noise, and is any of it predictable?

Measured here, per k:

  reproducibility  project both half-split profiles of the SAME perturbation
                   onto the top-k basis, take the residuals, and correlate
                   them. If two disjoint halves of the same cells disagree
                   about the residual, nothing can predict it.
  captured         how much of the reproducible signal the k-subspace holds:
                   replicate correlation of the PROJECTION, same halves.

Run: python -m src.stage9_residual
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1c import centred, fit_basis
from src.stage1r import halves_cp10k
from src.stage7_geometry import pdisc_geom

REPORTS = Path("reports")
MIN_CELLS_HALF = 10
LINES = ["K562_essential", "RPE1"]
K_GRID = (10, 20, 50, 100)


def replicate(A: np.ndarray, B: np.ndarray) -> dict:
    r = [np.corrcoef(a, b)[0, 1] for a, b in zip(A, B) if a.std() > 1e-12 and b.std() > 1e-12]
    med = float(np.median(r))
    return {"r_half": round(med, 4), "r_full": round(2 * med / (1 + med), 4),
            "pdisc": round(pdisc_geom(A, B, "z-cosine")["pdisc"], 4)}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--method", default="nmf", choices=["nmf", "pca"])
    args = ap.parse_args()
    rows = []
    for line in LINES:
        (A, B), n_half = halves_cp10k(line)
        ok = n_half >= MIN_CELLS_HALF
        Ya, Yb = centred(A[0], ok)[ok], centred(B[0], ok)[ok]
        full = centred((A[0] + B[0]) / 2.0, ok)[ok]
        base = replicate(Ya, Yb)
        rows.append({"line": line, "k": 0, "part": "whole profile", **base})
        print(f"[{line}] whole profile: r_full {base['r_full']:.3f} pdisc {base['pdisc']:.4f}")
        for k in K_GRID:
            H, project = fit_basis(full, k, args.method)
            Pa, Pb = project(Ya), project(Yb)
            for part, (U, V) in (("projection", (Pa, Pb)), ("residual", (Ya - Pa, Yb - Pb))):
                r = replicate(U, V)
                rows.append({"line": line, "k": k, "part": part, **r})
                print(f"  k={k:3d} {part:11s} r_full {r['r_full']:.3f} pdisc {r['pdisc']:.4f}")
    df = pd.DataFrame(rows)
    print("\n" + df.pivot_table(index=["line", "k"], columns="part",
                                values=["r_full", "pdisc"]).round(3).to_string())
    df.to_csv(REPORTS / f"stage9_residual_{args.method}.csv", index=False)
    with open(REPORTS / f"stage9_residual_{args.method}.json", "w") as fh:
        json.dump(df.to_dict("records"), fh, indent=1, default=str)
    print(f"wrote reports/stage9_residual_{args.method}.csv/json")


if __name__ == "__main__":
    main()
