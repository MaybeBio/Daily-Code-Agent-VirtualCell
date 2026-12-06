"""GO-pathway validation of an inferred edge list."""
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu
from sklearn.metrics import roc_auc_score, average_precision_score


def load_go_csv(go_csv_path: str):
    """Return (go_df, go_pairs) where go_pairs is a set of sorted (g1, g2) tuples."""
    go_df = pd.read_csv(go_csv_path, usecols=["source", "target"])
    s = go_df["source"].astype(str).to_numpy()
    t = go_df["target"].astype(str).to_numpy()
    pair_arr = np.sort(np.stack([s, t], axis=1), axis=1)
    return go_df, set(map(tuple, pair_arr))


def evaluate_edges_with_go(all_edges: pd.DataFrame, go_pairs: set, gene_names: list,
                           top_k_list=(100, 500, 1000, 5000),
                           score_col: str = "abs_partial_corr",
                           total_possible_pairs: int = None) -> dict:
    """Evaluate an edge list against a reference pair set."""
    gene_set = set(gene_names)
    if total_possible_pairs is None:
        total_possible_pairs = len(gene_set) * (len(gene_set) - 1) // 2
    filtered_go_pairs = {p for p in go_pairs if all(g in gene_set for g in p)}
    total_go_pairs = len(filtered_go_pairs)

    df = all_edges.copy()
    df["in_go"] = df["pair"].isin(filtered_go_pairs).astype(int)
    y_true = df["in_go"].values
    y_score = df[score_col].values

    if len(np.unique(y_true)) < 2:
        auroc = auprc = auroc_p_value = np.nan
    else:
        auroc = roc_auc_score(y_true, y_score)
        auprc = average_precision_score(y_true, y_score)
        auroc_p_value = mannwhitneyu(
            y_score[y_true == 1], y_score[y_true == 0], alternative="greater",
            method="asymptotic",
        ).pvalue
    baseline_auprc = y_true.mean()

    a = int(df["in_go"].sum())
    b = len(df) - a
    c = total_go_pairs - a
    d = total_possible_pairs - len(df) - c
    precision = a / len(df) if len(df) else 0
    recall = a / total_go_pairs if total_go_pairs else 0
    f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0
    odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
    all_edges_results = {
        "K": len(df), "overlap": a, "precision@K": precision,
        "recall@K": recall, "f1@K": f1,
        "fisher_odds_ratio": odds_ratio, "fisher_p_value": p_value,
    }

    df_sorted = df.sort_values(score_col, ascending=False).reset_index(drop=True)
    k_results = []
    for K in top_k_list:
        if K > len(df_sorted):
            continue
        top = df_sorted.head(K)
        a = int(top["in_go"].sum())
        b = K - a
        c = total_go_pairs - a
        d = total_possible_pairs - K - c
        precision = a / K
        recall = a / total_go_pairs if total_go_pairs else 0
        f1 = 2 * precision * recall / (precision + recall) if (precision + recall) else 0
        odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")
        k_results.append({
            "K": K, "overlap": a, "precision@K": precision,
            "recall@K": recall, "f1@K": f1,
            "fisher_odds_ratio": odds_ratio, "fisher_p_value": p_value,
        })
    k_results.append(all_edges_results)

    return {
        "total_possible_pairs": total_possible_pairs,
        "total_go_pairs_in_universe": total_go_pairs,
        "all_edges_results": all_edges_results,
        "auroc": auroc,
        "auroc_p_value": auroc_p_value,
        "auprc": auprc,
        "baseline_auprc": baseline_auprc,
        "auprc_fold_over_random": auprc / baseline_auprc if baseline_auprc else np.nan,
        "per_k": pd.DataFrame(k_results),
        "annotated_edges": df_sorted,
        "score_col": score_col,
    }
