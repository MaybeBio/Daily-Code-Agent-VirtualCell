"""Packet C (Finn): does the knockout ranking separate known IBD targets from other genes?

    python src/62_ko_known_targets.py [scores/scores_perturbation.csv]

Known targets = the 43-gene PURSUED list in src/drugability_eval.py (approved / trialled IBD drug
targets). Per cell type: drop rows with null null_z (genes in < 20 of 200 target cells), AUROC of
null_z for known vs other tested genes, and a two-sided permutation p (|AUROC - 0.5|, 2,000 label
shuffles, seed 0). Read-only: writes nothing.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("dev", ROOT / "src/drugability_eval.py")
dev = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dev)
PURSUED = set(dev.PURSUED)
N_PERM = 2000


def auroc(x: np.ndarray, y: np.ndarray) -> float:
    r = rankdata(x)
    n1, n0 = y.sum(), (~y).sum()
    return (r[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def main(path: str) -> None:
    df = pd.read_csv(ROOT / path)
    rng = np.random.default_rng(0)
    print(f"{path}; known-target list: {len(PURSUED)} genes")
    for ct, g in df.groupby("cell_type"):
        g = g[g.null_z.notna()]
        x = g.null_z.to_numpy()
        y = g.symbol.isin(PURSUED).to_numpy()
        a = auroc(x, y)
        perm = np.array([auroc(x, rng.permutation(y)) for _ in range(N_PERM)])
        p = (np.sum(np.abs(perm - 0.5) >= abs(a - 0.5)) + 1) / (N_PERM + 1)
        print(f"  {ct:10s} tested {len(g):5d}  known n = {int(y.sum()):2d}  AUROC {a:.3f}  "
              f"perm p {p:.3f}  known: {' '.join(sorted(g.symbol[y]))}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "scores/scores_perturbation.csv")
