"""
Does aggregating to pathway level buy reproducibility?

The measured ceiling on a gene-level profile is a replicate correlation of
0.212 in K562 and 0.425 in RPE1 (`stage1j_reliability.py`). That is the number
that closed the Jacobian route. It is a property of the TARGET, not of any
model -- so the other way to attack it is to change the target.

Averaging a profile over the members of a curated gene set trades resolution
for noise: 8,562 noisy genes become ~2,000 pathway scores, each averaging tens
of genes. If the response really is organised by pathway, the average keeps the
signal and cancels the noise, and a pathway-level profile reproduces better
than a gene-level one. If the response is not pathway-organised, averaging
destroys signal and noise at the same rate and nothing improves.

Measured here on exactly the same half-splits used for the gene-level number,
so the two are directly comparable: same cells, same controls, same pseudocount.

Run: python -m src.stage1q --line K562_essential
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1m import line_tables
from src.stage1p import all_sources

PROC = Path("data/proc")
REPORTS = Path("reports")
MIN_MEMBERS = 5
MIN_CELLS_HALF = 10


def pathway_matrix(sets: dict[str, list[str]], gmap: dict[str, int], n_genes: int):
    """Row-normalised membership matrix: score_p = mean logFC over members."""
    names, rows, cols = [], [], []
    for name, members in sets.items():
        idx = sorted({gmap[g] for g in set(members) if g in gmap})
        if len(idx) < MIN_MEMBERS:
            continue
        names.append(name)
        rows += [len(names) - 1] * len(idx)
        cols += idx
    M = np.zeros((len(names), n_genes))
    M[rows, cols] = 1.0
    M /= M.sum(1, keepdims=True)
    return names, M


def replicate_scores(A: np.ndarray, B: np.ndarray, ok: np.ndarray) -> dict:
    """Correlation per perturbation between the two halves, and the pdisc of a
    replicate over the same set."""
    rs = []
    for k in np.where(ok)[0]:
        a, b = A[k], B[k]
        if a.std() < 1e-12 or b.std() < 1e-12:
            continue
        rs.append(np.corrcoef(a, b)[0, 1])
    rs = np.array(rs)
    P, Q = A[ok], B[ok]
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-12)
    Qz = (Q - Q.mean(1, keepdims=True)) / (Q.std(1, keepdims=True) + 1e-12)
    S = Pz @ Qz.T / P.shape[1]
    rank = (S > np.diag(S)[:, None]).sum(1) / (len(P) - 1)
    return {"r_half_median": float(np.median(rs)),
            "r_full_spearman_brown": float(2 * np.median(rs) / (1 + np.median(rs))),
            "pdisc_replicate": float(rank.mean()),
            "frac_ranked_first": float((rank == 0).mean()),
            "n_features": int(A.shape[1])}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    args = ap.parse_args()
    d = line_tables(args.line)
    YA, YB = d["YA"], d["YB"]
    gmap = d["gmap"]
    n_genes = YA.shape[1]
    ok = d["n_half"] >= MIN_CELLS_HALF

    sources = all_sources()
    sources["everything pooled"] = {f"{s}:{k}": v for s, sets in sources.items()
                                    for k, v in sets.items()}

    rows = [{"features": "genes (no aggregation)", **replicate_scores(YA, YB, ok)}]
    print(f"[{args.line}] {int(ok.sum())} perturbations with >= {MIN_CELLS_HALF} cells per half")
    print(f"  genes: {rows[0]}")
    for name, sets in sources.items():
        names, M = pathway_matrix(sets, gmap, n_genes)
        if not names:
            continue
        r = {"features": name, "n_sets": len(names),
             **replicate_scores(YA @ M.T, YB @ M.T, ok)}
        # a null matched to THIS collection's set count and sizes: the question is
        # whether the curation matters, not whether averaging does
        rng = np.random.default_rng(0)
        Mr = np.zeros_like(M)
        for i, sz in enumerate((M > 0).sum(1)):
            Mr[i, rng.choice(n_genes, int(sz), replace=False)] = 1.0
        Mr /= Mr.sum(1, keepdims=True)
        null = replicate_scores(YA @ Mr.T, YB @ Mr.T, ok)
        r["null_r_full"] = null["r_full_spearman_brown"]
        r["null_pdisc"] = null["pdisc_replicate"]
        rows.append(r)
        print(f"  {name:44s} {len(names):5d} sets  r_full {r['r_full_spearman_brown']:.3f} "
              f"(null {null['r_full_spearman_brown']:.3f})  pdisc {r['pdisc_replicate']:.3f} "
              f"(null {null['pdisc_replicate']:.3f})")

    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / f"stage1q_pathway_level_{args.line}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage1q_pathway_level_{args.line}.json", "w") as fh:
        json.dump({"line": args.line, "rows": rows}, fh, indent=1)
    print(df.to_string(index=False))
    print(f"wrote reports/stage1q_pathway_level_{args.line}.csv/json")


if __name__ == "__main__":
    main()
