"""Score an edge list against the perturb-seq DE table used as a reference edge set."""
import os

import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests

from .go_eval import evaluate_edges_with_go

FDR_THRESH = 0.05
ABS_LOGFC_THRESH = 0.25


def load_de_reference(de_csv_path: str, universe_genes,
                      fdr_thresh: float = FDR_THRESH,
                      abs_logfc_thresh: float = ABS_LOGFC_THRESH):
    """Return (de_pairs, regulators, n_testable_pairs) for one dataset."""
    if not os.path.exists(de_csv_path):
        return None, None, None
    gene_set = set(map(str, universe_genes))

    df = pd.read_csv(de_csv_path)
    df["gene"] = df["gene"].astype(str)
    df["regulator"] = df["regulator"].astype(str)
    df = df[df["regulator"].isin(gene_set) & df["gene"].isin(gene_set)]

    regulators, pairs = set(), set()
    for reg, g in df.groupby("regulator"):
        g = g.dropna(subset=["p_value"])
        if g.empty:
            continue
        regulators.add(reg)
        fdr = multipletests(g["p_value"].values, method="fdr_bh")[1]
        keep = (fdr < fdr_thresh) & (np.abs(g["log_2_fold_change"].values) > abs_logfc_thresh)
        for target in g["gene"].values[keep]:
            if target != reg:                      # self-pairs are not edges
                pairs.add(tuple(sorted((reg, target))))

    n_g, n_r = len(gene_set), len(regulators)
    n_testable = n_g * (n_g - 1) // 2 - (n_g - n_r) * (n_g - n_r - 1) // 2
    return pairs, regulators, n_testable


def restrict_to_testable(all_edges: pd.DataFrame, regulators: set) -> pd.DataFrame:
    """The predicted edges that could have been called: at least one endpoint tested."""
    g1 = all_edges["gene1"].astype(str)
    g2 = all_edges["gene2"].astype(str)
    return all_edges[g1.isin(regulators) | g2.isin(regulators)]


def ensure_pair_column(all_edges: pd.DataFrame) -> pd.DataFrame:
    """A `pair` column of sorted tuples."""
    df = all_edges.copy()
    a = df["gene1"].astype(str).to_numpy()
    b = df["gene2"].astype(str).to_numpy()
    df["pair"] = list(map(tuple, np.sort(np.stack([a, b], axis=1), axis=1)))
    return df


def evaluate_edges_with_de(all_edges: pd.DataFrame, de_pairs: set, regulators: set,
                           n_testable_pairs: int, universe_genes,
                           top_k_list=(100, 500, 1000, 5000),
                           score_col: str = "abs_partial_corr") -> dict:
    """GO-style metrics against the DE reference, on the testable subgraph only."""
    df = ensure_pair_column(all_edges)
    df = restrict_to_testable(df, regulators)

    n_pos = int(df["pair"].isin(de_pairs).sum()) if len(df) else 0
    if len(df) == 0 or n_pos == 0:
        return {"auroc": np.nan, "auroc_p_value": np.nan, "auprc": np.nan,
                "baseline_auprc": np.nan, "auprc_fold_over_random": np.nan,
                "all_edges_results": {"K": len(df), "overlap": n_pos,
                                      "precision@K": np.nan, "recall@K": np.nan,
                                      "f1@K": np.nan, "fisher_odds_ratio": np.nan,
                                      "fisher_p_value": np.nan},
                "per_k": pd.DataFrame(),
                "n_edges_testable": len(df), "n_positive_in_edges": n_pos,
                "n_testable_pairs": n_testable_pairs, "n_de_pairs": len(de_pairs),
                "score_col": score_col}

    top_k_list = [k for k in top_k_list if k <= len(df)]
    res = evaluate_edges_with_go(
        all_edges=df, go_pairs=de_pairs, gene_names=list(map(str, universe_genes)),
        top_k_list=top_k_list, score_col=score_col,
        total_possible_pairs=n_testable_pairs,
    )
    res.update(n_edges_testable=len(df), n_positive_in_edges=n_pos,
               n_testable_pairs=n_testable_pairs, n_de_pairs=len(de_pairs))
    return res
